"""
-----------------------------------------------------------------------------------------
make_od_reproducibility_tsv.py
-----------------------------------------------------------------------------------------
Goal of the script:
Test whether the ocular dominance (OD) maps are reproducible: the runs of each eye are
split in two halves (each half = the same runs of both eyes), an OD map is computed in
each half and the two maps are correlated vertex by vertex, per ROI.
- GLM: same model as make_od_img.py (common pRF regressor of both eyes, one intercept
  per run), computed run by run so that any set of runs can be combined.
- Splits: od_splits (prf-analysis.yml), e.g. Bars01+Bars02 | Rings+Wedges,
  Bars01+Rings | Bars02+Wedges, Bars01+Wedges | Bars02+Rings.
- Map of a half, per ROI: (beta FE-LE - beta AE-RE) of each vertex / weighted mean
  (beta FE-LE + beta AE-RE) of the ROI.
- r = weighted Pearson correlation (mean pRF R2 of both eyes) of the two maps, and
  weighted Deming slope.
- Negative control (split od_crossed_split only): crossed labels, in each half pseudo-eye 1
  = first run of FE-LE + second run of AE-RE, pseudo-eye 2 = the reverse ("fake eyes").
Vertices: pRF post-fit thresholds applied to both eyes (as make_od_tsv.py).

For individual subjects: one row per ROI and split.
For groups: per subject and ROI, median over the splits (+ split of the negative control),
and tests per ROI: r > 0 (Wilcoxon one-sided), true r > crossed r (paired Wilcoxon,
one-sided), crossed r vs 0 (Wilcoxon two-sided), FDR over the ROIs.
-----------------------------------------------------------------------------------------
Input(s):
sys.argv[1]: main project directory
sys.argv[2]: project name (correspond to directory)
sys.argv[3]: subject name (e.g. sub-01, group-patient, group-control)
sys.argv[4]: analysis name (e.g. prf)
sys.argv[5]: server group (e.g. 327)
-----------------------------------------------------------------------------------------
Output(s):
{subject}_{fn_spec}_od-reproducibility.tsv (individual)
{group}_{fn_spec}_od-reproducibility.tsv, {group}_{fn_spec}_od-reproducibility-stats.tsv (group)
in derivatives/pp_data/{subject}/fsnative/{output_folder}/tsv
-----------------------------------------------------------------------------------------
To run:
1. cd to function
>> cd ~/projects/pRF_analysis/amblyo7T_prf/postproc/prf/postfit/
2. run python command
>> python make_od_reproducibility_tsv.py [main directory] [project name] [subject] [analysis name] [group]
-----------------------------------------------------------------------------------------
Exemple:
cd ~/projects/pRF_analysis/amblyo7T_prf/postproc/prf/postfit/
python make_od_reproducibility_tsv.py /scratch/mszinte/data amblyo7T_prf sub-01 prf 327
python make_od_reproducibility_tsv.py /scratch/mszinte/data amblyo7T_prf group-patient prf 327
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
from od_utils import (load_od_vertices, run_glm_sums, beta_from_sums, half_map, weighted_pearson,
                      weighted_deming_slope, bh_fdr)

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
splits = analysis_info['od_splits']                 # [[runs half A], [runs half B]] per split
crossed_split = analysis_info['od_crossed_split']   # index of the split used for the negative control
format_ = 'fsnative'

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
                    sums = run_glm_sums(main_dir, project_dir, subject, analysis_info, task_name, normalization,
                                        avg_method, analysis_name, data['roles'])
                    if sums is None:
                        continue

                    rows = []
                    for split_idx, (runs_A, runs_B) in enumerate(splits):
                        maps_b, maps_c = {}, {}
                        for half, (r1, r2) in zip(['A', 'B'], [runs_A, runs_B]):
                            maps_b[half] = (beta_from_sums(sums, [('FE-LE', r1), ('FE-LE', r2)]),
                                            beta_from_sums(sums, [('AE-RE', r1), ('AE-RE', r2)]))
                            maps_c[half] = (beta_from_sums(sums, [('FE-LE', r1), ('AE-RE', r2)]),
                                            beta_from_sums(sums, [('AE-RE', r1), ('FE-LE', r2)]))
                        finite = np.all([np.isfinite(b) for h in 'AB' for b in maps_b[h] + maps_c[h]], axis=0)
                        for roi in rois:
                            m = data['rois'][roi] & data['keep'] & finite
                            if m.sum() < min_vertices or data['weight'][m].sum() == 0:
                                continue
                            w = data['weight'][m]
                            od = {h: half_map(*maps_b[h], m, data['weight']) for h in 'AB'}
                            row = {'subject': subject, 'group': data['group'], 'roi': roi, 'split': split_idx + 1,
                                   'runs_A': '+'.join(map(str, runs_A)), 'runs_B': '+'.join(map(str, runs_B)),
                                   'n_vertices': int(m.sum()),
                                   'r_true': weighted_pearson(od['A'], od['B'], w),
                                   'deming_slope': weighted_deming_slope(od['A'], od['B'], w),
                                   'r_crossed': np.nan}
                            if split_idx == crossed_split:
                                od_c = {h: half_map(*maps_c[h], m, data['weight']) for h in 'AB'}
                                row['r_crossed'] = weighted_pearson(od_c['A'], od_c['B'], w)
                            rows.append(row)
                    out_fn = f'{tsv_dir}/{subject}_{fn_spec}_od-reproducibility.tsv'
                    pd.DataFrame(rows).to_csv(out_fn, sep='\t', na_rep='NaN', index=False)
                    print(f'Saving tsv: {out_fn}')

                # Group
                # -----
                else:
                    group_name = 'patient' if 'patient' in subject else 'control'
                    dfs = []
                    for subject_to_group in analysis_info[subject]:
                        fn = f'{main_dir}/{project_dir}/derivatives/pp_data/{subject_to_group}/{format_}/{output_folder}/tsv/{subject_to_group}_{fn_spec}_od-reproducibility.tsv'
                        if not os.path.isfile(fn):
                            print(f'[SKIP] missing {fn}')
                            continue
                        dfs.append(pd.read_table(fn, sep='\t'))
                    if not dfs:
                        continue
                    df_all = pd.concat(dfs, ignore_index=True)

                    # Per subject and ROI: median over the splits, and the negative-control split
                    df_group = (df_all.groupby(['subject', 'group', 'roi'], sort=False)[['r_true', 'deming_slope']]
                                .median().reset_index().rename(columns={'r_true': 'r_median', 'deming_slope': 'slope_median'}))
                    df_cross = (df_all[df_all.split == crossed_split + 1][['subject', 'roi', 'r_true', 'r_crossed']]
                                .rename(columns={'r_true': 'r_true_crossed_split'}))
                    df_group = df_group.merge(df_cross, on=['subject', 'roi'], how='left')
                    group_fn = f'{tsv_dir}/{subject}_{fn_spec}_od-reproducibility.tsv'
                    df_group.to_csv(group_fn, sep='\t', na_rep='NaN', index=False)
                    print(f'Saving tsv: {group_fn}')

                    # Tests per ROI
                    rows = []
                    for roi in rois:
                        d = df_group[df_group.roi == roi]
                        dc = d.dropna(subset=['r_true_crossed_split', 'r_crossed'])
                        r = d.r_median.dropna()
                        rows.append({'group': group_name, 'roi': roi, 'n': len(r),
                                     'r_median': r.median(), 'r_q25': r.quantile(0.25), 'r_q75': r.quantile(0.75),
                                     'slope_median': d.slope_median.median(),
                                     'r_true_crossed_split_median': dc.r_true_crossed_split.median(),
                                     'r_crossed_median': dc.r_crossed.median(),
                                     'p_r_vs_0': stats.wilcoxon(r, alternative='greater').pvalue if len(r) > 1 else np.nan,
                                     'p_true_vs_crossed': (stats.wilcoxon(dc.r_true_crossed_split, dc.r_crossed, alternative='greater').pvalue
                                                           if len(dc) > 1 else np.nan),
                                     'p_crossed_vs_0': stats.wilcoxon(dc.r_crossed).pvalue if len(dc) > 1 else np.nan})
                    df_stats = pd.DataFrame(rows)
                    for col in ['p_r_vs_0', 'p_true_vs_crossed', 'p_crossed_vs_0']:
                        df_stats[col + '_fdr'] = bh_fdr(df_stats[col])
                    stats_fn = f'{tsv_dir}/{subject}_{fn_spec}_od-reproducibility-stats.tsv'
                    df_stats.to_csv(stats_fn, sep='\t', na_rep='NaN', index=False)
                    print(f'Saving tsv: {stats_fn}')

# Define permission cmd
# print('Changing files permissions in {}/{}'.format(main_dir, project_dir))
# os.system("chmod -Rf 771 {}/{}".format(main_dir, project_dir))
# os.system("chgrp -Rf {} {}/{}".format(group, main_dir, project_dir))
