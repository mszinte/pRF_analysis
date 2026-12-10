# BIO7
# About
---
*We here study population receptive fields (pRF) measured at 7T (Siemens Terra) with a bar retinotopy task (task-RETINO, 2 runs of 156 TR, TR = 1.6 s).</br>*
*All the analyses are done in surface with both **fsnative** and **HCP 170k** format.</br>*
*Analysed participants: sub-2100546051, sub-2101067153, sub-2586443, sub-3242715, sub-4204762 (sub-2100822706 set aside: different anatomy, see settings.yml).</br>*
*Data quality notes: sub-2586443 shows no reproducible visual signal (inter-run correlation ~0, aberrant behavioural responses); sub-3242715 (scanned within meso7/mogad) shows ipsilateral pRFs in V1-V3 (possible left-right inverted display, to be checked).</br>*

# Authors (alphabetic order): 
---
Uriel LASCOMBES

# Data stucture and BIDS
---
- [x] BIDS conversion with BIDScoin
- [x] Copy events.tsv and matlab files from experiment repo (prfexp7t/data/BIO7, sub-1773_30 renamed sub-3242715, task-pRF renamed task-RETINO_dir-PA, run-01 renamed run-1) [copy_events_and_matfiles.py](preproc/bids/copy_events_and_matfiles.py)
- [x] Copy events in BIDS and create subject/session task events json with screen settings of each session [bids_conversion.py](preproc/bids/bids_conversion.py)
- [x] Validate bids format [https://bids-standard.github.io/bids-validator/] / alternately, use a docker [https://pypi.org/project/bids-validator/]


# Structural preprocessing 
---
### *Individual subject*
Anatomy is processed per session (fMRIPrep sessionwise, freesurfer subjects **sub-XX_ses-01**)
- [x] Copy singularity images (BIDSonym, SIAM, fMRIprep 25.2.7), templateflow (code/singularity/fmriprep_tf) and freesurfer license from CRASH (rsync -a /scratch/ulascombes/data/CRASH/code/ /scratch/ulascombes/data/bio7/code/)
- [x] Deface participants t1w image with bidsonym latest version [bidsonym_sbatch.py](../analysis_code/preproc/bids/bidsonym_sbatch.py)
- [x] Head tissue segmentation of all t1w with [SIAM](https://github.com/romainVala/SIAM) on gpu [siam_sbatch.py](../analysis_code/preproc/anatomical/siam_sbatch.py)
- [x] Create SIAM brain mask of each session (without dura mater and vessels) as fMRIprep derivative [siam_brainmask.py](../analysis_code/preproc/anatomical/siam_brainmask.py)
- [x] fMRIprep with anat-only option using SIAM brain mask and sessionwise anatomy [fmriprep_sbatch.py](../analysis_code/preproc/functional/fmriprep_sbatch.py)
  - sessionwise as CRASH: freesurfer subjects are named sub-XX_ses-01; pipeline and pycortex subjects are named sub-XX (session removed at pycortex import, as in other projects)
- [x] Create sagittal view video of the segmentation [sagital_view.py](../analysis_code/preproc/anatomical/sagital_view.py)
- [ ] Manual edit of brain segmentation only if needed [pial_edits.sh](../analysis_code/preproc/anatomical/pial_edits.sh) and [freesurfer_pial.py](../analysis_code/preproc/anatomical/freesurfer_pial.py)
- [x] Flattening of the cortex using [flatten_sbatch.py](../analysis_code/preproc/anatomical/flatten_sbatch.py) (with or without manual cut [cortex_cuts.sh](../analysis_code/preproc/anatomical/cortex_cuts.sh))

# Functional preprocessing 
---
### *Subject-level analysis*
Analyses are run on individual participant (**sub-XX**) surface (**fsnative**) or their projection on the HCP cifti format (**170k**)

- [x] fMRIprep [fmriprep_sbatch.py](../analysis_code/preproc/functional/fmriprep_sbatch.py)
- [x] Load freesurfer and import subject in pycortex db [freesurfer_import_pycortex.py](../analysis_code/preproc/functional/freesurfer_import_pycortex.py)
- [x] High-pass, z-score, anat [preproc_end.py](../analysis_code/preproc/functional/preproc_end.py) or to run on server [preproc_end_sbatch.py](../analysis_code/preproc/functional/preproc_end_sbatch.py)
- [x] Averaging across runs [averaging_sbatch.py](../analysis_code/preproc/functional/averaging_sbatch.py) using [averaging.py](preproc/functional/averaging.py)

# Inter-run correlations 
---
### *Subject-level analysis*
Analyses are run on individual participant (**sub-XX**) surface (**fsnative**) or their projection on the HCP cifti format (**170k**)

- [x] Compute inter-run correlation [compute_run_corr_sbatch](../analysis_code/preproc/functional/compute_run_corr_sbatch.py)
- [x] Make maps with pycortex [pycortex_maps_run_corr.py](../analysis_code/preproc/functional/pycortex_maps_run_corr.py) or [pycortex_maps_run_corr.sh](../analysis_code/preproc/functional/pycortex_maps_run_corr.sh)

# pRF 
---
### *Subject-level analysis*
Analyses are run on individual participant (**sub-XX**) surface (**fsnative**) or their projection on the HCP cifti format (**170k**)(**170k**).</br>

#### PRF ROIs
- [x] Create 170k MMP rois masks [create_rois-mmp_npz.py](../analysis_code/atlas/create_rois-mmp_npz.py)
- [x] Project MMP atlas on fsnative surface using freesurfer [freesurfer_project_mmp_fsnative.py](../analysis_code/postproc/prf/postfit/freesurfer_project_mmp_fsnative.py)
- [x] Make fsnative roi mmp npz and overlays [fsnative_mmp_rois.py](../analysis_code/postproc/prf/postfit/fsnative_mmp_rois.py)
- [x] Make ROIS files [make_rois_img.py](../analysis_code/postproc/prf/postfit/make_rois_img.py)
- [ ] Create flatmaps of ROIs [pycortex_maps_rois.py](../analysis_code/postproc/prf/postfit/pycortex_maps_rois.py) or [pycortex_maps_rois.sh](../analysis_code/postproc/prf/postfit/pycortex_maps_rois.sh)

#### Visual design
- [x] Create the visual matrix design [vdm_builder_prf.py](postproc/prf/fit/vdm_builder_prf.py) (one general VDM for all subjects, same sequence in all runs; fixation cross kept in the VDM as in CRASH)

#### PRF CSS fit
- [x] CSS fit on GPU, version 2 [prf_submit_css_jobs_gpu_v2.py](../analysis_code/postproc/prf/fit/prf_submit_css_jobs_gpu_v2.py)
  - first run (output folder `prf`): n stayed at its start value 0.5 (Adam epsilon 1e-7 too large for a whole hemisphere of z-scored data, see [test_css_n_prfmodel.ipynb](dev/test_css_n_prfmodel.ipynb))
  - [x] rerun with `sgd_adam_epsilon: 1.0e-12` (prf-analysis.yml), output folder `prfv2`, then all the steps below again
- [x] Compute CSS statistics [css_stats_sbatch.py](../analysis_code/postproc/prf/postfit/css_stats_sbatch.py)
- [x] Compute CSS fit derivatives [compute_css_derivatives.py](../analysis_code/postproc/prf/postfit/compute_css_derivatives.py)
- [x] Compute CSS population cortical magnification (CM) [css_pcm_sbatch.py](../analysis_code/postproc/prf/postfit/css_pcm_sbatch.py)
- [x] Make maps with pycortex [pycortex_maps_css.py](../analysis_code/postproc/prf/postfit/pycortex_maps_css.py) or [pycortex_maps_css.sh](../analysis_code/postproc/prf/postfit/pycortex_maps_css.sh)
- [x] Make general TSV with CSS pRF fit derivatives, statistics and CM [make_tsv_css.py](../analysis_code/postproc/prf/postfit/make_tsv_css.py)
- [x] Make ROIs figure specific TSV with CSS pRF fit derivatives, statistics and CM [make_rois_fig_tsv.py](../analysis_code/postproc/prf/postfit/make_rois_fig_tsv.py) or [make_rois_fig_tsv.sh](../analysis_code/postproc/prf/postfit/make_rois_fig_tsv.sh)
- [x] Make ROIs figure of CSS pRF fit derivatives, statistics and CM [make_rois_fig.py](../analysis_code/postproc/prf/postfit/make_rois_fig.py) or [make_rois_fig.sh](../analysis_code/postproc/prf/postfit/make_rois_fig.sh)
- [x] Merge all figures [merge_fig_prf.py](../analysis_code/postproc/prf/postfit/merge_fig_prf.py) or [merge_fig_prf.sh](../analysis_code/postproc/prf/postfit/merge_fig_prf.sh)

### *Group-level analysis*
ROI-based group analysis of the individual results (**group**: all subjects of settings.yml, fsnative and 170k TSVs of each subject). No template (template_avg / sub-hcp1.6mm) analysis.</br>
*sub-2586443 and sub-3242715 are included for now (see About).*</br>

#### PRF CSS fit
- [ ] Make ROIs figure specific TSV with CSS pRF fit derivatives, statistics and CM for **group** [make_rois_fig_tsv.py](../analysis_code/postproc/prf/postfit/make_rois_fig_tsv.py)
- [ ] Make ROIs figure of CSS pRF fit derivatives, statistics and CM for **group** [make_rois_fig.py](../analysis_code/postproc/prf/postfit/make_rois_fig.py)
- [ ] Merge all figures for **group** [merge_fig_prf.py](../analysis_code/postproc/prf/postfit/merge_fig_prf.py)
