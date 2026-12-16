"""
-----------------------------------------------------------------------------------------
pycortex_patches_od.py
-----------------------------------------------------------------------------------------
Goal of the script:
Make flatmap patches of the ocular dominance (OD) index, oriented FE-LE - AE-RE
(red = FE-LE stronger, blue = AE-RE stronger; patients: fellow / amblyopic eye,
controls: left / right eye), zoomed on both V1s (od_patch_roi) around the occipital pole.
Vertices: pRF post-fit thresholds applied to both eyes; transparency = mean pRF R2 of both
eyes (flatmap_alpha_range). Colour scale: flatmap_od_scale.
For individual subjects: one patch per subject (png).
For groups: grid of the patches of the subjects of the group (png and pdf) + colour bar.
-----------------------------------------------------------------------------------------
Input(s):
sys.argv[1]: main project directory
sys.argv[2]: project name (correspond to directory)
sys.argv[3]: subject name (e.g. sub-01, group-patient, group-control)
sys.argv[4]: analysis name (e.g. prf)
sys.argv[5]: server group (e.g. 327)
-----------------------------------------------------------------------------------------
Output(s):
{subject}_{fn_spec}_od-patch.png in derivatives/pp_data/{subject}/fsnative/{output_folder}/pycortex/flatmaps_od
{group}_{fn_spec}_od-patches.png/.pdf and _od-patches-colorbar.pdf in .../{group}/fsnative/{output_folder}/figures
-----------------------------------------------------------------------------------------
To run:
1. cd to function
>> cd ~/projects/pRF_analysis/amblyo7T_prf/postproc/prf/postfit/
2. run python command
>> python pycortex_patches_od.py [main directory] [project name] [subject] [analysis name] [group]
-----------------------------------------------------------------------------------------
Exemple:
cd ~/projects/pRF_analysis/amblyo7T_prf/postproc/prf/postfit/
python pycortex_patches_od.py /scratch/mszinte/data amblyo7T_prf sub-01 prf 327
python pycortex_patches_od.py /scratch/mszinte/data amblyo7T_prf group-patient prf 327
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
import cortex
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.colors as mcolors
from matplotlib.cm import ScalarMappable

# Personal imports
sys.path.insert(0, "{}/../../../utils".format(os.getcwd()))
sys.path.append("{}/../../../../analysis_code/utils".format(os.getcwd()))
from settings_utils import load_settings
from pycortex_utils import set_pycortex_config_file
from od_utils import load_od_vertices, od_index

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
od_scale = analysis_info['flatmap_od_scale']
alpha_range = analysis_info['flatmap_alpha_range']
patch_roi = analysis_info['od_patch_roi']
zoom_margin = analysis_info['od_patch_zoom_margin']
zoom_factor = analysis_info['od_patch_zoom_factor']
patch_width_inch = analysis_info['od_patch_width_inch']
n_per_row = analysis_info['od_patch_subjects_per_row']
format_ = 'fsnative'
pp_dir = f'{main_dir}/{project_dir}/derivatives/pp_data'
cmap_od = plt.get_cmap('coolwarm')                # positive (FE-LE stronger) = red, negative (AE-RE stronger) = blue

cortex_dir = f"{pp_dir}/cortex"
set_pycortex_config_file(cortex_dir)
participants_df = pd.read_table(os.path.join(main_dir, project_dir, 'participants.tsv'))


def vertex_rgb(subj, values, rsq):
    """Pycortex VertexRGB of the OD index, alpha = pRF R2."""
    norm = mcolors.Normalize(vmin=od_scale[0], vmax=od_scale[1])
    rgb = (cmap_od(norm(np.nan_to_num(values)))[:, :3] * 255).astype(np.uint8)
    alpha = np.clip((rsq - alpha_range[0]) / (alpha_range[1] - alpha_range[0]), 0, 1)
    alpha[~np.isfinite(values)] = 0
    alpha = (alpha * 255).astype(np.uint8)
    return cortex.VertexRGB(red=rgb[:, 0], green=rgb[:, 1], blue=rgb[:, 2], subject=subj,
                            alpha=alpha).blend_curvature(alpha)


def patch_bounds(subj, roi_mask, n_vert_L):
    """Flatmap box around both patch ROIs (+ margin), zoomed around its centre by zoom_factor."""
    (lpts, _), (rpts, _) = cortex.db.get_surf(subj, 'flat', nudge=True)
    idx = np.where(roi_mask)[0]
    pts = np.vstack([lpts[idx[idx < n_vert_L], :2], rpts[idx[idx >= n_vert_L] - n_vert_L, :2]])
    (xmin, ymin), (xmax, ymax) = pts.min(0), pts.max(0)
    cx, cy = (xmin + xmax) / 2, (ymin + ymax) / 2
    hw = (xmax - xmin) * (1 + zoom_margin) / 2 * zoom_factor
    hh = (ymax - ymin) * (1 + zoom_margin) / 2 * zoom_factor
    return cx - hw, cx + hw, cy - hh, cy + hh


def colorbar(fig, cax):
    cb = fig.colorbar(ScalarMappable(norm=mcolors.Normalize(od_scale[0], od_scale[1]), cmap=cmap_od),
                      cax=cax, orientation='horizontal')
    cb.set_ticks([od_scale[0], 0, od_scale[1]])
    cb.set_label('←  AE-RE stronger      OD index      FE-LE stronger  →')


for normalization in normalizations:
    for avg_method in avg_methods:
        for rois_method_format in rois_methods[format_]:
            for task_name in od_task_names:
                fn_spec = f"task-{task_name}_{preproc_prep}_{filtering}_{normalization}_{avg_method}_{rois_method_format}"
                patch_fn = lambda subj: f'{pp_dir}/{subj}/{format_}/{output_folder}/pycortex/flatmaps_od/{subj}_{fn_spec}_od-patch.png'

                # Individual subject: one patch
                if 'group' not in subject:
                    data = load_od_vertices(main_dir, project_dir, subject, analysis_info, task_name, normalization,
                                            avg_method, analysis_name, rois_method_format, participants_df)
                    if data is None:
                        continue
                    values = od_index(data['beta_fe'], data['beta_ae'])
                    values[~data['keep']] = np.nan
                    xmin, xmax, ymin, ymax = patch_bounds(subject, data['rois'][patch_roi], data['n_vert_L'])
                    overlay_fn = f'{cortex_dir}/db/{subject}/overlays_{rois_method_format}.svg'
                    fig = cortex.quickshow(vertex_rgb(subject, values, data['weight']), depth=1, thick=1, sampler='nearest',
                                           with_curvature=True, nanmean=True, with_labels=False, with_colorbar=False,
                                           with_borders=True, curvature_brightness=0.6, curvature_contrast=0.2,
                                           overlay_file=overlay_fn if os.path.isfile(overlay_fn) else None)
                    ax = fig.axes[0]
                    ax.axis([xmin, xmax, ymin, ymax])
                    ax.set_position([0, 0, 1, 1])
                    ax.axis('off')
                    fig.set_size_inches(patch_width_inch, patch_width_inch * (ymax - ymin) / (xmax - xmin))
                    os.makedirs(os.path.dirname(patch_fn(subject)), exist_ok=True)
                    fig.savefig(patch_fn(subject), dpi=300, pad_inches=0)
                    plt.close(fig)
                    print(f'Saving patch: {patch_fn(subject)}')

                # Group: grid of the patches
                else:
                    group_subjects = [s for s in analysis_info[subject] if os.path.isfile(patch_fn(s))]
                    if not group_subjects:
                        print(f'[SKIP] no patch found for {subject}')
                        continue
                    fig_dir = f'{pp_dir}/{subject}/{format_}/{output_folder}/figures'
                    os.makedirs(fig_dir, exist_ok=True)
                    n_rows = int(np.ceil(len(group_subjects) / n_per_row))
                    img_h, img_w = plt.imread(patch_fn(group_subjects[0])).shape[:2]
                    panel_w = 3.2
                    fig, axes = plt.subplots(n_rows, n_per_row, squeeze=False,
                                             figsize=(n_per_row * panel_w, n_rows * (panel_w * img_h / img_w + 0.5)))
                    for ax in axes.ravel():
                        ax.axis('off')
                    for i, s in enumerate(group_subjects):
                        ax = axes[divmod(i, n_per_row)]
                        ax.imshow(plt.imread(patch_fn(s)))
                        ax.set_title(s, fontsize=11, fontweight='bold', pad=4,
                                     color='red' if s == analysis_info['od_target_subject'] else 'black')
                    plt.tight_layout()
                    colorbar(fig, fig.add_axes([0.35, -0.04, 0.3, 0.02]))
                    for ext in ['png', 'pdf']:
                        fn = f'{fig_dir}/{subject}_{fn_spec}_od-patches.{ext}'
                        fig.savefig(fn, dpi=300, bbox_inches='tight')
                        print(f'Saving: {fn}')
                    plt.close(fig)
                    fig, ax = plt.subplots(figsize=(4, 0.6))
                    colorbar(fig, ax)
                    fig.savefig(f'{fig_dir}/{subject}_{fn_spec}_od-patches-colorbar.pdf', bbox_inches='tight')
                    plt.close(fig)

# Define permission cmd
# print('Changing files permissions in {}/{}'.format(main_dir, project_dir))
# os.system("chmod -Rf 771 {}/{}".format(main_dir, project_dir))
# os.system("chgrp -Rf {} {}/{}".format(group, main_dir, project_dir))
