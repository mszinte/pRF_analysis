"""
-----------------------------------------------------------------------------------------
make_od_fig.py
-----------------------------------------------------------------------------------------
Goal of the script:
Make the figures of the ocular dominance (OD) analysis from the TSVs of make_od_tsv.py.
- od-pref: weighted % of vertices preferring FE-LE per ROI (median and 25-75 % across
  subjects, one symbol per subject, stars = within-group test, FDR)
- od-index: weighted median of the vertex OD index per ROI (same layout)
- od-pref-subjects: % of vertices preferring FE-LE of each subject (bars from 50 %)
- od-index-subjects: distribution of the vertex OD index of each subject (violins),
  black tick = weighted median (dot of od-index)
- od-clin (group-patient): OD index vs acuity difference (logMAR AE - FE), lines with and
  without the subjects of od_clin_excluded_subjects, colour = significance
group-patient: amblyopes and controls (the group-control TSVs are loaded if present).
group-control: controls only. Individual subject: od-pref-subjects and od-index-subjects
of that subject.
-----------------------------------------------------------------------------------------
Input(s):
sys.argv[1]: main project directory
sys.argv[2]: project name (correspond to directory)
sys.argv[3]: subject name (e.g. sub-01, group-patient, group-control)
sys.argv[4]: analysis name (e.g. prf)
sys.argv[5]: server group (e.g. 327)
-----------------------------------------------------------------------------------------
Output(s):
{subject}_{fn_spec}_od-*.pdf in derivatives/pp_data/{subject}/fsnative/{output_folder}/figures
-----------------------------------------------------------------------------------------
To run:
1. cd to function
>> cd ~/projects/pRF_analysis/amblyo7T_prf/postproc/prf/postfit/
2. run python command
>> python make_od_fig.py [main directory] [project name] [subject] [analysis name] [group]
-----------------------------------------------------------------------------------------
Exemple:
cd ~/projects/pRF_analysis/amblyo7T_prf/postproc/prf/postfit/
python make_od_fig.py /scratch/mszinte/data amblyo7T_prf group-patient prf 327
python make_od_fig.py /scratch/mszinte/data amblyo7T_prf sub-01 prf 327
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
from od_utils import delta_logmar
from plot_utils import od_group_plot, od_subject_bar_plot, od_violin_plot, od_clin_plot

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
participants_df = pd.read_table(os.path.join(main_dir, project_dir, 'participants.tsv'))
pp_dir = f'{main_dir}/{project_dir}/derivatives/pp_data'

# Subjects shown and group TSVs loaded
if subject == 'group-patient':
    groups_to_load = ['group-patient', 'group-control']
elif subject == 'group-control':
    groups_to_load = ['group-control']
else:
    groups_to_load = []


def ticks(values, step, top=None, bottom=None):
    """Closed axis ticks covering the values (multiples of step)."""
    lo = bottom if bottom is not None else min(0, np.floor(np.nanmin(values) / step) * step)
    hi = top if top is not None else max(step, np.ceil(np.nanmax(values) / step) * step)
    return np.round(np.arange(lo, hi + step / 2, step), 3)


for normalization in normalizations:
    for avg_method in avg_methods:
        for rois_method_format in rois_methods[format_]:
            rois = list(analysis_info[rois_method_format].keys())
            for task_name in od_task_names:
                fn_spec = f"task-{task_name}_{preproc_prep}_{filtering}_{normalization}_{avg_method}_{rois_method_format}"
                fig_dir = f'{pp_dir}/{subject}/{format_}/{output_folder}/figures'
                os.makedirs(fig_dir, exist_ok=True)
                tsv = lambda subj, kind: f'{pp_dir}/{subj}/{format_}/{output_folder}/tsv/{subj}_{fn_spec}_{kind}.tsv'

                # Load the summary TSVs (subjects x ROIs) and the stats
                if 'group' not in subject:
                    if not os.path.isfile(tsv(subject, 'od')):
                        print(f'[SKIP] missing {tsv(subject, "od")}')
                        continue
                    df = pd.read_table(tsv(subject, 'od'), sep='\t')
                    df_stats = pd.DataFrame()
                else:
                    dfs, dfs_stats = [], []
                    for g in groups_to_load:
                        if os.path.isfile(tsv(g, 'od')):
                            dfs.append(pd.read_table(tsv(g, 'od'), sep='\t'))
                            dfs_stats.append(pd.read_table(tsv(g, 'od-stats'), sep='\t'))
                        else:
                            print(f'[SKIP] missing {tsv(g, "od")}')
                    if not dfs:
                        continue
                    df, df_stats = pd.concat(dfs, ignore_index=True), pd.concat(dfs_stats, ignore_index=True)
                subjects_shown = [s for s in analysis_info['group-patient'] + analysis_info['group-control']
                                  if s in df.subject.values]

                # Vertex TSVs (violins)
                df_vertex = pd.concat([pd.read_table(tsv(s, 'od-vertex'), sep='\t',
                                                     usecols=['subject', 'roi', 'od_index', 'weight'])
                                       for s in subjects_shown if os.path.isfile(tsv(s, 'od-vertex'))], ignore_index=True)

                figure_info = analysis_info.copy()
                figure_info['rois'] = rois
                figure_info['subjects'] = analysis_info['group-patient'] + analysis_info['group-control']
                p_of = lambda measure: {(r.group, r.roi): r.p_fdr for r in df_stats[df_stats.measure == measure].itertuples()} \
                    if not df_stats.empty else {}
                saved = []

                # Group figures
                if 'group' in subject:
                    fig = od_group_plot(df, p_of('pref_fe_le'), figure_info, [('pref_fe_le', '', 'FE-LE')],
                                        '←  more AE-RE      Vertices (%)      more FE-LE  →', np.linspace(0, 100, 5),
                                        tick_fmt='{:.0f}', ref=50)
                    saved.append((fig, 'od-pref'))
                    fig = od_group_plot(df, p_of('od_index'), figure_info, [('od_index', '', 'OD index')],
                                        '←  AE-RE stronger      OD index      FE-LE stronger  →',
                                        ticks(df.od_index, analysis_info['od_index_tick_step']), tick_fmt='{:.1f}', ref=0)
                    saved.append((fig, 'od-index'))

                # Subject by subject
                fig = od_subject_bar_plot(df, figure_info, 'pref_fe_le', 50,
                                          '←  more AE-RE      % FE-LE      more FE-LE  →', np.arange(0, 101, 25))
                saved.append((fig, 'od-pref-subjects'))
                fig = od_violin_plot(df_vertex, df, figure_info, '←  AE-RE      OD index      FE-LE  →',
                                     np.array(analysis_info['od_violin_ticks']))
                saved.append((fig, 'od-index-subjects'))

                # Correlation with the depth of amblyopia
                if subject == 'group-patient' and os.path.isfile(tsv(subject, 'od-clin')):
                    df_clin = pd.read_table(tsv(subject, 'od-clin'), sep='\t', keep_default_na=False, na_values=['NaN'])
                    df_pat = df[df.group == 'patient'].copy()
                    df_pat['delta_logmar'] = df_pat.subject.map(delta_logmar(participants_df))
                    fig = od_clin_plot(df_pat, df_clin, figure_info, 'OD index, median',
                                       ticks(df_pat.od_index, 0.2, top=analysis_info['od_clin_y_max']))
                    saved.append((fig, 'od-clin'))

                for fig, name in saved:
                    fig_fn = f'{fig_dir}/{subject}_{fn_spec}_{name}.pdf'
                    print(f'Saving pdf: {fig_fn}')
                    fig.write_image(fig_fn)

# Define permission cmd
# print('Changing files permissions in {}/{}'.format(main_dir, project_dir))
# os.system("chmod -Rf 771 {}/{}".format(main_dir, project_dir))
# os.system("chgrp -Rf {} {}/{}".format(group, main_dir, project_dir))
