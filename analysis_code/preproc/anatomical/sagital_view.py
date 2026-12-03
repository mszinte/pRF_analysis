"""
-----------------------------------------------------------------------------------------
sagital_view.py
-----------------------------------------------------------------------------------------
Goal of the script:
Make freeview video of segmentation (to run before and after manual edit) in sagittal
(default), coronal or axial view
-----------------------------------------------------------------------------------------
Input(s):
sys.argv[1]: main project directory
sys.argv[2]: project name (correspond to directory)
sys.argv[3]: freesurfer subject name (e.g. sub-01 or sub-01_ses-01)
sys.argv[4]: video name ('before_edit', 'after_edit')
sys.argv[5]: view (optional: 'sagittal' (default), 'coronal' or 'axial')
-----------------------------------------------------------------------------------------
Output(s):
Video and images of the brain segmentation (vid/{video name}[_{view}])
-----------------------------------------------------------------------------------------
To run:
0. TO RUN LOCALLY WITH FREEWIEW INSTALLED (not on server)
1. cd to function
>> cd ~/disks/meso_H/projects/pRF_analysis/analysis_code/preproc/anatomical/
2. run python command
python sagital_view.py [main directory] [project name] [subject num] [video name] [view]
-----------------------------------------------------------------------------------------
Exemple:
cd ~/disks/meso_H/projects/pRF_analysis/analysis_code/preproc/anatomical/
python sagital_view.py ~/disks/meso_S/data/ RetinoMaps sub-01 before_edit
python sagital_view.py ~/disks/meso_S/data/ amblyo7T_prf sub-01 published
python sagital_view.py ~/disks/meso_shared/ CRASH sub-2100563718_ses-preseason siam_mask
python sagital_view.py ~/disks/meso_shared/ CRASH sub-2100563718_ses-preseason siam_mask coronal
-----------------------------------------------------------------------------------------
# Written by Martin Szinte (martin.szinte@gmail.com)
Edited by Uriel Lascombes (uriel.lascombes@laposte.net)
-----------------------------------------------------------------------------------------
"""
# imports modules
import os
import sys
import ipdb
import numpy as np
import nibabel as nb
import subprocess as sb
deb = ipdb.set_trace

# Inputs
main_dir = sys.argv[1]
project_dir = sys.argv[2]
subject = sys.argv[3]
vid_name = sys.argv[4]
if len(sys.argv) > 5: view = sys.argv[5]
else: view = 'sagittal'
if view not in ['sagittal', 'coronal', 'axial']: sys.exit("view must be 'sagittal', 'coronal' or 'axial'")
if view != 'sagittal': vid_name = '{}_{}'.format(vid_name, view)

fs_dir = "{}/{}/derivatives/fmriprep/freesurfer/{}".format(main_dir, project_dir, subject)
vid_dir = "{}/vid/{}".format(fs_dir, vid_name)
os.makedirs(vid_dir, exist_ok=True)
image_dir = "{}/img".format(vid_dir)
os.makedirs(image_dir, exist_ok=True)

# list commands
anat_cmd = '-v {}:grayscale=10,100'.format('{}/mri/T1.mgz'.format(fs_dir))
volumes_cmd = '-f {fs_dir}/surf/lh.white:color=red:edgecolor=red \
-f {fs_dir}/surf/rh.white:color=red:edgecolor=red \
-f {fs_dir}/surf/lh.pial:color=white:edgecolor=white \
-f {fs_dir}/surf/rh.pial:color=white:edgecolor=white \
-layout 1'.format(fs_dir = fs_dir)

# slices covering the brainmask (voxel grid depends on resolution: 256 at 1 mm,
# 320 at 0.8 mm with freesurfer -hires at 7T). Freesurfer volumes are LIA:
# voxel axis 0 = sagittal slices, axis 1 = axial slices, axis 2 = coronal slices
brainmask_img = nb.load('{}/mri/brainmask.mgz'.format(fs_dir))
brainmask_data = np.asarray(brainmask_img.dataobj) > 0
slice_axis = {'sagittal': 0, 'axial': 1, 'coronal': 2}[view]
other_axes = tuple(ax for ax in range(3) if ax != slice_axis)
slice_idx = np.where(brainmask_data.any(axis=other_axes))[0]
margin = 2
s_start = max(slice_idx.min() - margin, 0)
s_end = min(slice_idx.max() + margin + 1, brainmask_data.shape[slice_axis])
center = [dim // 2 for dim in brainmask_data.shape]
print('{} slices {} to {} (volume {})'.format(view, s_start, s_end - 1, brainmask_data.shape))

slice_cmd = ''
for s_num in np.arange(s_start, s_end):
    s_name = '{:03d}'.format(s_num)
    voxel = list(center)
    voxel[slice_axis] = s_num
    slice_cmd += ' -slice {} {} {} \n -ss {}/{}.png \n'.format(voxel[0], voxel[1], voxel[2], image_dir, s_name)

# main command
freeview_cmd = '{} {} -viewport {} {}-quit '.format(anat_cmd, volumes_cmd, view, slice_cmd)

# save command in shell file
sh_fn = "{}/{}_{}.sh".format(vid_dir, subject, vid_name)
of = open(sh_fn, 'w')
of.write(freeview_cmd)
of.close()

# run freeview cmd
sb.call('freeview -cmd {}'.format(sh_fn), shell=True)

# convert images in video
mk_vid_cmd = 'ffmpeg -framerate 5 -pattern_type glob -i "{}/*.png" -b:v 2M -c:v mpeg4 {}/{}_{}.mp4'.format(
    image_dir, vid_dir, subject, vid_name)
os.system(mk_vid_cmd)
