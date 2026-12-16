"""
-----------------------------------------------------------------------------------------
make_od_reproducibility_fig.py
-----------------------------------------------------------------------------------------
Goal of the script:
Make the figures of the reproducibility of the ocular dominance (OD) maps from the TSVs of
make_od_reproducibility_tsv.py (and make_od_tsv.py for od-reproducibility-vs-od).
- od-reproducibility: correlation r between the OD maps of two halves of the runs per ROI
  (median of the splits), median and 25-75 % across subjects, one symbol per subject,
  stars = r > 0 (FDR)
- od-reproducibility-control: same r in the negative-control split, true eyes (solid) vs
  crossed labels (hatched), stars = true > crossed (FDR)
- od-reproducibility-heatmap: r of each subject (rows) in each ROI (columns)
- od-reproducibility-vs-od: r vs OD index of each subject, one panel per ROI
group-patient: amblyopes and controls (the group-control TSVs are loaded if present).
group-control: controls only. Individual subject: heat map of that subject.
-----------------------------------------------------------------------------------------
Input(s):
sys.argv[1]: main project directory
sys.argv[2]: project name (correspond to directory)
sys.argv[3]: subject name (e.g. sub-01, group-patient, group-control)
sys.argv[4]: analysis name (e.g. prf)
sys.argv[5]: server group (e.g. 327)
-----------------------------------------------------------------------------------------
Output(s):
{subject}_{fn_spec}_od-reproducibility*.pdf in derivatives/pp_data/{subject}/fsnative/{output_folder}/figures
-----------------------------------------------------------------------------------------
To run:
1. cd to function
>> cd ~/projects/pRF_analysis/amblyo7T_prf/postproc/prf/postfit/
2. run python command
>> python make_od_reproducibility_fig.py [main directory] [project name] [subject] [analysis name] [group]
-----------------------------------------------------------------------------------------
Exemple:
cd ~/projects/pRF_analysis/amblyo7T_prf/postproc/prf/postfit/
python make_od_reproducibility_fig.py /scratch/mszinte/data amblyo7T_prf group-patient prf 327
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
import plotly.io as pio
# No 'Loading MathJax' box in the PDFs (kaleido >= 1: pio.defaults, older: pio.kaleido.scope)
try:
    pio.defaults.mathjax = None
except AttributeError:
    pio.kaleido.scope.mathjax = None

# Personal imports
sys.path.insert(0, "{}/../../../utils".format(os.getcwd()))
sys.path.append("{}/../../../../analysis_code/utils".format(os.getcwd()))
from settings_utils import load_settings
from plot_utils import od_group_plot, od_heatmap_plot, od_scatter_rois_plot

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
format_ = 'fsnative'
pp_dir = f'{main_dir}/{project_dir}/derivatives/pp_data'

if subject == 'group-patient':
    groups_to_load = ['group-patient', 'group-control']
elif subject == 'group-control':
    groups_to_load = ['group-control']
else:
    groups_to_load = []

for normalization in normalizations:
    for avg_method in avg_methods:
        for rois_method_format in rois_methods[format_]:
            rois = list(analysis_info[rois_method_format].keys())
            for task_name in od_task_names:
                fn_spec = f"task-{task_name}_{preproc_prep}_{filtering}_{normalization}_{avg_method}_{rois_method_format}"
                fig_dir = f'{pp_dir}/{subject}/{format_}/{output_folder}/figures'
                os.makedirs(fig_dir, exist_ok=True)
                tsv = lambda subj, kind: f'{pp_dir}/{subj}/{format_}/{output_folder}/tsv/{subj}_{fn_spec}_{kind}.tsv'
                figure_info = analysis_info.copy()
                figure_info['rois'] = rois
                figure_info['subjects'] = analysis_info['group-patient'] + analysis_info['group-control']
                saved = []

                # Individual subject: median r over the splits
                if 'group' not in subject:
                    if not os.path.isfile(tsv(subject, 'od-reproducibility')):
                        print(f'[SKIP] missing {tsv(subject, "od-reproducibility")}')
                        continue
                    d = pd.read_table(tsv(subject, 'od-reproducibility'), sep='\t')
                    d = d.groupby(['subject', 'group', 'roi'], sort=False).r_true.median().reset_index(name='r_median')
                    saved.append((od_heatmap_plot(d, figure_info), 'od-reproducibility-heatmap'))

                # Groups
                else:
                    dfs, dfs_stats, dfs_od = [], [], []
                    for g in groups_to_load:
                        if not os.path.isfile(tsv(g, 'od-reproducibility')):
                            print(f'[SKIP] missing {tsv(g, "od-reproducibility")}')
                            continue
                        dfs.append(pd.read_table(tsv(g, 'od-reproducibility'), sep='\t'))
                        dfs_stats.append(pd.read_table(tsv(g, 'od-reproducibility-stats'), sep='\t'))
                        if os.path.isfile(tsv(g, 'od')):
                            dfs_od.append(pd.read_table(tsv(g, 'od'), sep='\t'))
                    if not dfs:
                        continue
                    df, df_stats = pd.concat(dfs, ignore_index=True), pd.concat(dfs_stats, ignore_index=True)
                    p_r = {(r.group, r.roi): r.p_r_vs_0_fdr for r in df_stats.itertuples()}
                    p_c = {(r.group, r.roi): r.p_true_vs_crossed_fdr for r in df_stats.itertuples()}
                    r_ticks = np.array(analysis_info['od_reproducibility_ticks'])

                    fig = od_group_plot(df, p_r, figure_info, [('r_median', '', 'True eyes')],
                                        'OD map correlation between halves (r)', r_ticks, tick_fmt='{:.1f}', ref=0)
                    saved.append((fig, 'od-reproducibility'))
                    fig = od_group_plot(df, p_c, figure_info,
                                        [('r_true_crossed_split', '', 'True eyes'), ('r_crossed', '/', 'Crossed labels (control)')],
                                        'OD map correlation, control split (r)', r_ticks, tick_fmt='{:.1f}', ref=0)
                    saved.append((fig, 'od-reproducibility-control'))
                    saved.append((od_heatmap_plot(df, figure_info), 'od-reproducibility-heatmap'))
                    if dfs_od:
                        d_rep = df.merge(pd.concat(dfs_od)[['subject', 'roi', 'od_index']], on=['subject', 'roi'], how='left')
                        fig = od_scatter_rois_plot(d_rep, figure_info, 'od_index', 'r_median', 'OD index',
                                                   'Map correlation between halves (r)',
                                                   np.array(analysis_info['od_scatter_od_ticks']), r_ticks)
                        saved.append((fig, 'od-reproducibility-vs-od'))

                for fig, name in saved:
                    fig_fn = f'{fig_dir}/{subject}_{fn_spec}_{name}.pdf'
                    print(f'Saving pdf: {fig_fn}')
                    fig.write_image(fig_fn)

# Define permission cmd
# print('Changing files permissions in {}/{}'.format(main_dir, project_dir))
# os.system("chmod -Rf 771 {}/{}".format(main_dir, project_dir))
# os.system("chgrp -Rf {} {}/{}".format(group, main_dir, project_dir))
