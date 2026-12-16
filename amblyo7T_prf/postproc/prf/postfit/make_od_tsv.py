"""
-----------------------------------------------------------------------------------------
make_od_tsv.py
-----------------------------------------------------------------------------------------
Goal of the script:
Make the TSVs of the ocular dominance (OD) analysis from the OD images of make_od_img.py.
Vertices: pRF post-fit thresholds applied to both eyes, weight = mean pRF R2 of both eyes.
Eyes are oriented FE-LE / AE-RE (patients: fellow / amblyopic eye; controls: left / right eye).

For individual subjects:
- vertex TSV: one row per vertex (roi, beta of each eye, OD index, weight, eccentricity)
- summary TSV: per ROI, number of vertices, weighted % of vertices preferring each eye
  (beta FE-LE > beta AE-RE) and weighted median of the vertex OD index (both betas > 0)

For groups (group-patient, group-control):
- group TSV: the individual summary TSVs of the subjects of the group, stacked
- stats TSV: per ROI and measure, median / 25-75 % across subjects and Wilcoxon test
  (% FE-LE vs 50 %, OD index vs 0; patients one-sided FE > AE, controls two-sided),
  FDR over the ROIs
- group-patient only, clin TSV: Spearman correlation (one-sided, rho > 0) of the OD index
  with the acuity difference (logMAR AE - FE) per ROI, all patients and without the
  subjects of od_clin_excluded_subjects, FDR over the ROIs
-----------------------------------------------------------------------------------------
Input(s):
sys.argv[1]: main project directory
sys.argv[2]: project name (correspond to directory)
sys.argv[3]: subject name (e.g. sub-01, group-patient, group-control)
sys.argv[4]: analysis name (e.g. prf)
sys.argv[5]: server group (e.g. 327)
-----------------------------------------------------------------------------------------
Output(s):
{subject}_{fn_spec}_od-vertex.tsv, {subject}_{fn_spec}_od.tsv (individual)
{group}_{fn_spec}_od.tsv, {group}_{fn_spec}_od-stats.tsv, group-patient_{fn_spec}_od-clin.tsv (group)
in derivatives/pp_data/{subject}/fsnative/{output_folder}/tsv
-----------------------------------------------------------------------------------------
To run:
1. cd to function
>> cd ~/projects/pRF_analysis/amblyo7T_prf/postproc/prf/postfit/
2. run python command
>> python make_od_tsv.py [main directory] [project name] [subject] [analysis name] [group]
-----------------------------------------------------------------------------------------
Exemple:
cd ~/projects/pRF_analysis/amblyo7T_prf/postproc/prf/postfit/
python make_od_tsv.py /scratch/mszinte/data amblyo7T_prf sub-01 prf 327
python make_od_tsv.py /scratch/mszinte/data amblyo7T_prf group-patient prf 327
-----------------------------------------------------------------------------------------
Written by Uriel Lascombes (uriel.lascombes@laposte.net)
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
import numpy as np
import pandas as pd
from scipy import stats

# Personal imports
sys.path.insert(0, "{}/../../../utils".format(os.getcwd()))
sys.path.append("{}/../../../../analysis_code/utils".format(os.getcwd()))
from settings_utils import load_settings
from pycortex_utils import set_pycortex_config_file
from od_utils import (load_od_vertices, od_index, weighted_median, weighted_quantile, bh_fdr, delta_logmar)

# Inputs
main_dir = sys.argv[1]
project_dir = sys.argv[2]
subject = sys.argv[3]
analysis_name = sys.argv[4]
group = sys.argv[5]

# Load settings
base_dir = os.path.abspath(os.path.join(os.getcwd(), "../../../../"))
settings = load_settings([os.path.join(base_dir, project_dir, f) for f in
                          ["settings.yml", f"{analysis_name}-analysis.yml", "figure-settings.yml"]])
analysis_info = settings[0]
output_folder = analysis_info['output_folder']
preproc_prep = analysis_info['preproc_prep']
filtering = analysis_info['filtering']
normalizations = analysis_info['normalization']
avg_methods = analysis_info['avg_methods']
rois_methods = analysis_info['rois_methods']
od_task_names = analysis_info['od_task_names']
min_vertices = analysis_info['od_min_vertices']
clin_excluded = analysis_info['od_clin_excluded_subjects']
format_ = 'fsnative'                       # OD analysis run on the individual surfaces

# Participants
participants_df = pd.read_table(os.path.join(main_dir, project_dir, 'participants.tsv'))

# Set pycortex db and colormaps
cortex_dir = "{}/{}/derivatives/pp_data/cortex".format(main_dir, project_dir)
set_pycortex_config_file(cortex_dir)

for normalization in normalizations:
    for avg_method in avg_methods:
        for rois_method_format in rois_methods[format_]:
            rois = list(analysis_info[rois_method_format].keys())
            for task_name in od_task_names:
                fn_spec = f"task-{task_name}_{preproc_prep}_{filtering}_{normalization}_{avg_method}_{rois_method_format}"
                tsv_dir = f'{main_dir}/{project_dir}/derivatives/pp_data/{subject}/{format_}/{output_folder}/tsv'
                os.makedirs(tsv_dir, exist_ok=True)

                # Individual subject
                # ------------------
                if 'group' not in subject:
                    data = load_od_vertices(main_dir, project_dir, subject, analysis_info, task_name, normalization,
                                            avg_method, analysis_name, rois_method_format, participants_df)
                    if data is None:
                        continue
                    od_all = od_index(data['beta_fe'], data['beta_ae'])
                    vert_rows, summary_rows = [], []
                    for roi in rois:
                        m = data['rois'][roi] & data['keep']
                        if m.sum() < min_vertices:
                            print(f'[SKIP] {subject} {roi}: {m.sum()} vertices')
                            continue
                        b_fe, b_ae, w, od = data['beta_fe'][m], data['beta_ae'][m], data['weight'][m], od_all[m]
                        vert_rows.append(pd.DataFrame({'subject': subject, 'group': data['group'], 'roi': roi,
                                                       'num_vert': np.where(m)[0],
                                                       'hemi': np.where(np.where(m)[0] < data['n_vert_L'], 'hemi-L', 'hemi-R'),
                                                       'beta_fe_le': b_fe, 'beta_ae_re': b_ae, 'od_index': od,
                                                       'weight': w, 'prf_ecc': data['ecc'][m]}))
                        pref_fe = 100 * np.sum(w * (b_fe > b_ae)) / np.sum(w) if np.sum(w) > 0 else np.nan
                        summary_rows.append({'subject': subject, 'group': data['group'], 'roi': roi,
                                             'fe_le_eye': data['roles']['FE-LE'], 'ae_re_eye': data['roles']['AE-RE'],
                                             'n_vertices': int(m.sum()), 'n_vertices_od': int(np.isfinite(od).sum()),
                                             'pref_fe_le': pref_fe, 'pref_ae_re': 100 - pref_fe,
                                             'od_index': weighted_median(od, w),
                                             'od_q05': weighted_quantile(od, w, 0.05), 'od_q25': weighted_quantile(od, w, 0.25),
                                             'od_q75': weighted_quantile(od, w, 0.75), 'od_q95': weighted_quantile(od, w, 0.95)})
                    vert_fn = f'{tsv_dir}/{subject}_{fn_spec}_od-vertex.tsv'
                    pd.concat(vert_rows, ignore_index=True).to_csv(vert_fn, sep='\t', na_rep='NaN', index=False)
                    print(f'Saving tsv: {vert_fn}')
                    sum_fn = f'{tsv_dir}/{subject}_{fn_spec}_od.tsv'
                    pd.DataFrame(summary_rows).to_csv(sum_fn, sep='\t', na_rep='NaN', index=False)
                    print(f'Saving tsv: {sum_fn}')

                # Group
                # -----
                else:
                    group_name = 'patient' if 'patient' in subject else 'control'
                    subjects_to_group = analysis_info[subject]
                    dfs = []
                    for subject_to_group in subjects_to_group:
                        fn = f'{main_dir}/{project_dir}/derivatives/pp_data/{subject_to_group}/{format_}/{output_folder}/tsv/{subject_to_group}_{fn_spec}_od.tsv'
                        if not os.path.isfile(fn):
                            print(f'[SKIP] missing {fn}')
                            continue
                        dfs.append(pd.read_table(fn, sep='\t'))
                    if not dfs:
                        continue
                    df_group = pd.concat(dfs, ignore_index=True)
                    group_fn = f'{tsv_dir}/{subject}_{fn_spec}_od.tsv'
                    df_group.to_csv(group_fn, sep='\t', na_rep='NaN', index=False)
                    print(f'Saving tsv: {group_fn}')

                    # Within-group tests per ROI
                    alternative = 'greater' if group_name == 'patient' else 'two-sided'
                    stats_rows = []
                    for measure, h0 in [('pref_fe_le', 50), ('od_index', 0)]:
                        rows = []
                        for roi in rois:
                            v = df_group[df_group.roi == roi][measure].dropna()
                            p = stats.wilcoxon(v - h0, alternative=alternative).pvalue if len(v) > 1 else np.nan
                            rows.append({'group': group_name, 'roi': roi, 'measure': measure, 'h0': h0, 'n': len(v),
                                         'median': v.median(), 'q25': v.quantile(0.25), 'q75': v.quantile(0.75),
                                         'test': 'wilcoxon', 'alternative': alternative, 'p': p})
                        rows = pd.DataFrame(rows)
                        rows['p_fdr'] = bh_fdr(rows.p)
                        stats_rows.append(rows)
                    stats_fn = f'{tsv_dir}/{subject}_{fn_spec}_od-stats.tsv'
                    pd.concat(stats_rows, ignore_index=True).to_csv(stats_fn, sep='\t', na_rep='NaN', index=False)
                    print(f'Saving tsv: {stats_fn}')

                    # Correlation with the depth of amblyopia (patients)
                    if group_name == 'patient':
                        dlm = delta_logmar(participants_df)
                        df_group['delta_logmar'] = df_group.subject.map(dlm)
                        clin_rows = []
                        for version, excluded in [('all', []), ('excluded', clin_excluded)]:
                            rows = []
                            for roi in rois:
                                d = df_group[(df_group.roi == roi) & ~df_group.subject.isin(excluded)].dropna(subset=['od_index', 'delta_logmar'])
                                if len(d) > 4:
                                    rho, p = stats.spearmanr(d.delta_logmar, d.od_index, alternative='greater')
                                else:
                                    rho, p = np.nan, np.nan
                                rows.append({'roi': roi, 'version': version, 'excluded': ','.join(excluded),
                                             'measure': 'od_index', 'n': len(d), 'rho': rho, 'p': p})
                            rows = pd.DataFrame(rows)
                            rows['p_fdr'] = bh_fdr(rows.p)
                            clin_rows.append(rows)
                        clin_fn = f'{tsv_dir}/{subject}_{fn_spec}_od-clin.tsv'
                        pd.concat(clin_rows, ignore_index=True).to_csv(clin_fn, sep='\t', na_rep='NaN', index=False)
                        print(f'Saving tsv: {clin_fn}')

# Define permission cmd
# print('Changing files permissions in {}/{}'.format(main_dir, project_dir))
# os.system("chmod -Rf 771 {}/{}".format(main_dir, project_dir))
# os.system("chgrp -Rf {} {}/{}".format(group, main_dir, project_dir))
