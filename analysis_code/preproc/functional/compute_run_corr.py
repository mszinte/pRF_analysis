"""
-----------------------------------------------------------------------------------------
compute_run_corr.py
-----------------------------------------------------------------------------------------
Goal of the script:
Computer inter-run correlations
-----------------------------------------------------------------------------------------
Input(s):
sys.argv[1]: main project directory
sys.argv[2]: project name (correspond to directory)
sys.argv[3]: subject name
sys.argv[4]: group of shared data (e.g. 327)
-----------------------------------------------------------------------------------------
Output(s):
# Inter-run correlation files
-----------------------------------------------------------------------------------------
To run:
1. cd to function
>> cd ~/projects/pRF_analysis/analysis_code/preproc/functional/
2. run python command
python compute_run_corr.py [main directory] [project name] [subject name] [group]
-----------------------------------------------------------------------------------------
Exemple:
cd ~/projects/pRF_analysis/analysis_code/preproc/functional/
python compute_run_corr.py /scratch/mszinte/data RetinoMaps sub-01 327
python compute_run_corr.py /scratch/mszinte/data RetinoMaps template_avg 327
-----------------------------------------------------------------------------------------
Written by Martin Szinte (martin.szinte@gmail.com)
and Uriel Lascombes (uriel.lascombes@laposte.net)
-----------------------------------------------------------------------------------------
"""
# Stop warnings
import warnings
warnings.filterwarnings("ignore")

# Debug
import ipdb
deb = ipdb.set_trace

# General imports
import os
import sys
import glob
import datetime
import numpy as np
import nibabel as nb
import itertools as it
from scipy import stats

# Personal imports
sys.path.append("{}/../../utils".format(os.getcwd()))
from surface_utils import load_surface , make_surface_image
from maths_utils import linear_regression_surf, multipletests_surface, median_subject_template
from settings_utils import load_settings

# Time
start_time = datetime.datetime.now()

# Inputs
main_dir = sys.argv[1]
project_dir = sys.argv[2]
subject = sys.argv[3]
group = sys.argv[4]

# Load settings
base_dir = os.path.abspath(os.path.join(os.getcwd(), "../../../"))
settings_path = os.path.join(base_dir, project_dir, "settings.yml")
settings = load_settings([settings_path])
analysis_info = settings[0]

tasks = analysis_info['task_names']
sessions = analysis_info['sessions']
formats = analysis_info['formats']
extensions = analysis_info['extensions']
fdr_alpha = analysis_info['fdr_alpha']
maps_names = analysis_info['maps_names_corr']
subjects = analysis_info['subjects']
preproc_prep = analysis_info['preproc_prep']
filtering = analysis_info['filtering']
# [NORMALIZATION] list of normalizations, looped over below
# AVANT : normalization = analysis_info['normalization']
normalizations = analysis_info['normalization']
averaging_templates = analysis_info['averaging_templates']

# Index
slope_idx, intercept_idx, rvalue_idx, pvalue_idx, stderr_idx, \
    trs_idx, corr_pvalue_5pt_idx, corr_pvalue_1pt_idx = 0, 1, 2, 3, 4, 5, 6, 7
        
# template_avg exception
if subject != 'template_avg':
    
    # [NORMALIZATION] loop over normalizations (inside the if/elif: the template branch reassigns `subject`)
    for normalization in normalizations:
        print('{}, computing inter-run correlation...'.format(subject))
        # make extension folders
        corr_temp_dir = "{}/{}/derivatives/temp_data/{}_corr".format(main_dir, project_dir, subject)
        os.makedirs(corr_temp_dir, exist_ok=True)
    
        # Find all the filtered files 
        preproc_fns = []
        for format_, extension in zip(formats, extensions):
            list_ = glob.glob("{}/{}/derivatives/pp_data/{}/{}/func/{}_{}_{}/*_*.{}".format(
                main_dir, project_dir, subject, format_, 
                preproc_prep, filtering, normalization, 
                extension))
            preproc_fns.extend(list_)
    
        # Split filtered files  depending of their nature
        preproc_fsnative_hemi_L, preproc_fsnative_hemi_R, preproc_170k = [], [], []
        for subtype in preproc_fns:
            if "hemi-L" in subtype:
                preproc_fsnative_hemi_L.append(subtype)
            elif "hemi-R" in subtype:
                preproc_fsnative_hemi_R.append(subtype)
            elif "170k" in subtype:
                preproc_170k.append(subtype)
            
        preproc_files_list = [preproc_fsnative_hemi_L,
                              preproc_fsnative_hemi_R,
                              preproc_170k]
    
        # Inter-run correlations    
        for preproc_files in preproc_files_list:
            for task in tasks:
                # Defind output files names 
                preproc_files_task = [file for file in preproc_files if 'task-{}'.format(task) in file]

                print(task, len(preproc_files_task), preproc_files_task)

                if not preproc_files_task or len(preproc_files_task) < 2:
                    print('No, or only onefiles for {}'.format(task))
                    continue
            
                if preproc_files_task[0].find('hemi-L') != -1: hemi = 'hemi-L'
                elif preproc_files_task[0].find('hemi-R') != -1: hemi = 'hemi-R'
                else: hemi = None
    
                # Load preproc files to have meta and header
                preproc_img, preproc_data = load_surface(fn=preproc_files_task[0])
            
                # Compute the combination 
                combis = list(it.combinations(preproc_files_task, 2))
    
                # Load data and compute the correlations
                corr_stats_fns = []
                for combi_num, combi in enumerate(combis):
                    a_img, a_data = load_surface(fn=combi[0])
                    b_img, b_data = load_surface(fn=combi[1])
                    combi_task_corr = linear_regression_surf(bold_signal=a_data, 
                                                              model_prediction=b_data,
                                                              correction='fdr_tsbh',
                                                              alpha=fdr_alpha)
                
                    # Save combi files in temp_data
                    if hemi: combi_corr_fn = "{}/{}_task-{}_{}_{}_{}_{}_corr-combi-{}_bold.func.gii".format(
                        corr_temp_dir, subject, task, hemi, 
                        preproc_prep, filtering, normalization, 
                        combi_num)
                    else: combi_corr_fn = "{}/{}_task-{}_{}_{}_{}_corr-combi-{}_bold.dtseries.nii".format(
                        corr_temp_dir, subject, task, 
                        preproc_prep, filtering, normalization, 
                        combi_num)
    
                    print("Combi corr save: {}".format(combi_corr_fn))
                    corr_stats_fns.append(combi_corr_fn)
                    combi_corr_img = make_surface_image(data=combi_task_corr,
                                                  source_img=preproc_img, 
                                                  maps_names=maps_names)
                    nb.save(combi_corr_img, combi_corr_fn)
                
                # Median
                corr_stats_img, corr_stats_data = load_surface(fn=corr_stats_fns[0])
                corr_stats_data_median = np.zeros(corr_stats_data.shape)
            
                # [CORRECTION #18] vraie mediane sur toutes les paires de runs (10 paires pour 5 runs pRF) au lieu de la mediane de proche en proche
                # AVANT : for n_run, corr_stats_fn in enumerate(corr_stats_fns):
                # AVANT : # Load data
                # AVANT : corr_stats_img, corr_stats_data = load_surface(fn=corr_stats_fn)
                # AVANT : # median
                # AVANT : if n_run == 0: corr_stats_data_median = np.copy(corr_stats_data)
                # AVANT : else: corr_stats_data_median = np.nanmedian(np.array([corr_stats_data_median, corr_stats_data]),
                # AVANT : axis=0)
                corr_stats_datas = []
                for n_run, corr_stats_fn in enumerate(corr_stats_fns):
                    # Load data 
                    corr_stats_img, corr_stats_data = load_surface(fn=corr_stats_fn)
                    corr_stats_datas.append(corr_stats_data)
        
                # median
                corr_stats_data_median = np.nanmedian(np.stack(corr_stats_datas, axis=0), axis=0)
            
                # Compute two sided corrected p-values
                t_statistic = corr_stats_data_median[slope_idx, :] / corr_stats_data_median[stderr_idx, :]
                # [CORRECTION #18] ddl pris sur tous les vertex : si le vertex 0 etait NaN, tous les p devenaient NaN
                # AVANT : degrees_of_freedom = corr_stats_data_median[trs_idx, 0] - 2
                degrees_of_freedom = np.nanmax(corr_stats_data_median[trs_idx, :]) - 2 
                p_values = 2 * (1 - stats.t.cdf(abs(t_statistic), df=degrees_of_freedom)) 
                corrected_p_values = multipletests_surface(pvals=p_values, 
                                                            correction='fdr_tsbh', 
                                                            alpha=fdr_alpha)
                corr_stats_data_median[pvalue_idx, :] = p_values
                corr_stats_data_median[corr_pvalue_5pt_idx, :] = corrected_p_values[0,:]
                corr_stats_data_median[corr_pvalue_1pt_idx, :] = corrected_p_values[1,:]

                # Export result
                if hemi:
                    corr_dir = "{}/{}/derivatives/pp_data/{}/fsnative/corr/{}_{}_{}_corr/".format(
                        main_dir, project_dir, subject, 
                        preproc_prep, filtering, normalization)
                    os.makedirs(corr_dir, exist_ok=True)
                    cor_fn = "{}/{}_task-{}_{}_{}_{}_{}_corr_bold.func.gii".format(
                        corr_dir, subject, task, hemi,
                        preproc_prep, filtering, normalization)
                else:
                    corr_dir = "{}/{}/derivatives/pp_data/{}/170k/corr/{}_{}_{}_corr/".format(
                        main_dir, project_dir, subject, 
                        preproc_prep, filtering, normalization)   
                    os.makedirs(corr_dir, exist_ok=True)
                    cor_fn = "{}/{}_task-{}_{}_{}_{}_corr_bold.dtseries.nii".format(
                        corr_dir, subject, task, 
                        preproc_prep, filtering, normalization)
    
                print("Corr save: {}".format(cor_fn))
                corr_img = make_surface_image(data=corr_stats_data_median,
                                              source_img=preproc_img, 
                                              maps_names=maps_names)
                nb.save(corr_img, cor_fn)
    
        print('Deleting temp directory: {}'.format(corr_temp_dir))
        os.system("rm -Rfd {}".format(corr_temp_dir))

elif subject == 'template_avg':
    # [NORMALIZATION] loop over normalizations
    for normalization in normalizations:
        for averaging_template_name, averaging_template_format in averaging_templates.items(): 
            print('{}, Median corr across subject...'. format(averaging_template_name))
        
            # find all the subject correlations
            for task in tasks:
                subjects_task_corr = []

                for subject in subjects: 
                    corr_dir = '{}/{}/derivatives/pp_data/{}/{}/corr/{}_{}_{}_corr'.format(
                        main_dir, project_dir, subject, averaging_template_format,
                        preproc_prep, filtering, normalization)
                    subjects_task_corr += ["{}/{}_task-{}_{}_{}_{}_corr_bold.dtseries.nii".format(
                        corr_dir, subject, task, preproc_prep, filtering, normalization)]
    
            
                # median across subject
                img, data_task_corr_median = median_subject_template(fns=subjects_task_corr)
            
                # Compute two sided corrected p-values
                t_statistic = data_task_corr_median[slope_idx, :] / data_task_corr_median[stderr_idx, :]
                # [CORRECTION #18] meme correction que la branche sujet : ddl pris sur tous les vertex
                # AVANT : degrees_of_freedom = data_task_corr_median[trs_idx, 0] - 2
                degrees_of_freedom = np.nanmax(data_task_corr_median[trs_idx, :]) - 2 
                p_values = 2 * (1 - stats.t.cdf(abs(t_statistic), df=degrees_of_freedom)) 
                corrected_p_values = multipletests_surface(pvals=p_values, 
                                                           correction='fdr_tsbh', 
                                                           alpha=fdr_alpha)
                data_task_corr_median[pvalue_idx, :] = p_values
                data_task_corr_median[corr_pvalue_5pt_idx, :] = corrected_p_values[0,:]
                data_task_corr_median[corr_pvalue_1pt_idx, :] = corrected_p_values[1,:]
                
                # Export results
                template_cor_dir = "{}/{}/derivatives/pp_data/{}/{}/corr/{}_{}_{}_corr".format(main_dir, project_dir, averaging_template_name, averaging_template_format, preproc_prep, filtering, normalization)

                os.makedirs(template_cor_dir, exist_ok=True)
            
                template_cor_fn = "{}/{}_task-{}_{}_{}_{}_corr_bold.dtseries.nii".format(
                    template_cor_dir, averaging_template_name, task, preproc_prep, filtering, normalization)
            
                print("save: {}".format(template_cor_fn))
                template_corr_img = make_surface_image(
                    data=data_task_corr_median, source_img=img, maps_names=maps_names)
                nb.save(template_corr_img, template_cor_fn)

# Time
end_time = datetime.datetime.now()
print("\nStart time:\t{start_time}\nEnd time:\t{end_time}\nDuration:\t{dur}".format(
        start_time=start_time,
        end_time=end_time,
        dur=end_time - start_time))

# Define permission cmd
print('Changing files permissions in {}/{}'.format(main_dir, project_dir))
os.system("chmod -Rf 771 {}/{}".format(main_dir, project_dir))
os.system("chgrp -Rf {} {}/{}".format(group, main_dir, project_dir))