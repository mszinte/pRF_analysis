#!/bin/bash

# set -x   # uncomment to trace every command
set -euo pipefail

#####################################################
# Written by Marco Bedini (marco.bedini@univ-amu.fr)

# Goal: Resample intertask results from 170k to 91k
# Note: The ADAP_BARY_AREA method is recommended for ordinary metric data, 
# because it should use all data while downsampling, unlike BARYCENTRIC
# Note: the -largest flag is always applied, otherwise the output
# is no longer made of discrete values in the 1-7 range
# Every resampled output is tagged with the resampling method (METHOD)
# Usage: checkout submit_resample_job.py in this folder
#####################################################

# Resampling method tag appended to every resampled output filename
METHOD="adap-bary"

# Get the intertask results path
TASK_RESULTS="/scratch/mszinte/data/RetinoMaps/derivatives/pp_data"
# [NORMALIZATION] preprocessing label of the intertask results to resample (was hard-coded as fmriprep_dct_z-score)
# NORMALIZATION must be one of the normalizations listed in RetinoMaps/settings.yml
NORMALIZATION="z-score"
PREPROC_LABEL="fmriprep_dct_${NORMALIZATION}"
ATLAS="/scratch/mszinte/data/RetinoMaps/derivatives/pp_data/atlas"

	for i in 01 02 03 04 05 06 07 08 09 11 12 13 14 17 20 21 22 23 24 25;
	do
	
	# Output dirs for every subject
	mkdir -p "/scratch/mszinte/data/RetinoMaps/derivatives/pp_data/sub-${i}/91k/rest/seed/source_170k"
	OUT_DIR1="$TASK_RESULTS/sub-${i}/91k/rest/seed/source_170k"
	mkdir -p "/scratch/mszinte/data/RetinoMaps/derivatives/pp_data/sub-${i}/91k/rest/seed/dest_91k"
	OUT_DIR2="$TASK_RESULTS/sub-${i}/91k/rest/seed/dest_91k"
	mkdir -p "/scratch/mszinte/data/RetinoMaps/derivatives/pp_data/sub-${i}/91k/rest/target"
	OUT_DIR3="$TASK_RESULTS/sub-${i}/91k/rest/target"

		### 1. Separate the results by hemisphere
		wb_command -cifti-separate "$TASK_RESULTS/sub-${i}/170k/intertask/intertask_derivatives/sub-${i}_task-Sac-Pur-pRF_${PREPROC_LABEL}_loo-avg_intertask.dtseries.nii" \
			COLUMN -metric CORTEX_LEFT \
			"$OUT_DIR1/sub-${i}_170k_intertask_Sac-Pur-pRF_left_hemi.shape.gii";

		wb_command -cifti-separate "$TASK_RESULTS/sub-${i}/170k/intertask/intertask_derivatives/sub-${i}_task-Sac-Pur-pRF_${PREPROC_LABEL}_loo-avg_intertask.dtseries.nii" \
			COLUMN -metric CORTEX_RIGHT \
			"$OUT_DIR1/sub-${i}_170k_intertask_Sac-Pur-pRF_right_hemi.shape.gii";

		### 2. Resample from 170k to 91k
		wb_command -metric-resample \
			"$OUT_DIR1/sub-${i}_170k_intertask_Sac-Pur-pRF_left_hemi.shape.gii" \
			"$ATLAS/fsLR/tpl-fsLR_hemi-L_den-59k_sphere.surf.gii" \
			"$ATLAS/fsLR/tpl-fsLR_hemi-L_den-32k_sphere.surf.gii" \
			ADAP_BARY_AREA \
			"$OUT_DIR2/sub-${i}_91k_intertask_Sac-Pur-pRF_left_hemi_${METHOD}.shape.gii" \
			-area-metrics "$ATLAS/fsLR/tpl-fsLR_hemi-L_den-59k_desc-vaavg_midthickness.shape.gii" \
			"$ATLAS/fsLR/tpl-fsLR_hemi-L_den-32k_desc-vaavg_midthickness.shape.gii" \
			-largest;
			
		wb_command -metric-resample \
			"$OUT_DIR1/sub-${i}_170k_intertask_Sac-Pur-pRF_right_hemi.shape.gii" \
			"$ATLAS/fsLR/tpl-fsLR_hemi-R_den-59k_sphere.surf.gii" \
			"$ATLAS/fsLR/tpl-fsLR_hemi-R_den-32k_sphere.surf.gii" \
			ADAP_BARY_AREA \
			"$OUT_DIR2/sub-${i}_91k_intertask_Sac-Pur-pRF_right_hemi_${METHOD}.shape.gii" \
			-area-metrics "$ATLAS/fsLR/tpl-fsLR_hemi-R_den-59k_desc-vaavg_midthickness.shape.gii" \
			"$ATLAS/fsLR/tpl-fsLR_hemi-R_den-32k_desc-vaavg_midthickness.shape.gii" \
			-largest;

		### 3. Import labels to rename them and change the color map (using Uriel's rgb convention)
		wb_command -metric-label-import "$OUT_DIR2/sub-${i}_91k_intertask_Sac-Pur-pRF_left_hemi_${METHOD}.shape.gii" \
			"$ATLAS/intertask_label_list.txt" \
			"$OUT_DIR2/sub-${i}_91k_intertask_Sac-Pur-pRF_lh_renamed_cmap_${METHOD}.label.gii" && \
		
		wb_command -metric-label-import "$OUT_DIR2/sub-${i}_91k_intertask_Sac-Pur-pRF_right_hemi_${METHOD}.shape.gii" \
			"$ATLAS/intertask_label_list.txt" \
			"$OUT_DIR2/sub-${i}_91k_intertask_Sac-Pur-pRF_rh_renamed_cmap_${METHOD}.label.gii";

		### 4. Mask the pRF + GLM results with the Glasser macro-regions
		wb_command -label-mask "$OUT_DIR2/sub-${i}_91k_intertask_Sac-Pur-pRF_lh_renamed_cmap_${METHOD}.label.gii" \
			"$ATLAS/mmp1/atlas-Glasser_space-fsLR_den-32k_filtered_ROIs_left_hemi.shape.gii" \
			"$OUT_DIR2/sub-${i}_91k_intertask_Sac-Pur-pRF_lh_renamed_masked_cmap_${METHOD}.label.gii";

		wb_command -label-mask "$OUT_DIR2/sub-${i}_91k_intertask_Sac-Pur-pRF_rh_renamed_cmap_${METHOD}.label.gii" \
			"$ATLAS/mmp1/atlas-Glasser_space-fsLR_den-32k_filtered_ROIs_right_hemi.shape.gii" \
			"$OUT_DIR2/sub-${i}_91k_intertask_Sac-Pur-pRF_rh_renamed_masked_cmap_${METHOD}.label.gii";

		### 5. Loop over each label to generate separate metric files

		# Pursuit
		wb_command -gifti-label-to-roi "$OUT_DIR2/sub-${i}_91k_intertask_Sac-Pur-pRF_lh_renamed_masked_cmap_${METHOD}.label.gii" \
			"$OUT_DIR2/sub-${i}_91k_intertask_Pur_lh_${METHOD}.shape.gii" -name Pursuit -map 2 && \
		wb_command -gifti-label-to-roi "$OUT_DIR2/sub-${i}_91k_intertask_Sac-Pur-pRF_rh_renamed_masked_cmap_${METHOD}.label.gii" \
			"$OUT_DIR2/sub-${i}_91k_intertask_Pur_rh_${METHOD}.shape.gii" -name Pursuit -map 2;

		# Saccade
		wb_command -gifti-label-to-roi "$OUT_DIR2/sub-${i}_91k_intertask_Sac-Pur-pRF_lh_renamed_masked_cmap_${METHOD}.label.gii" \
			"$OUT_DIR2/sub-${i}_91k_intertask_Sac_lh_${METHOD}.shape.gii" -name Saccade -map 3 && \
		wb_command -gifti-label-to-roi "$OUT_DIR2/sub-${i}_91k_intertask_Sac-Pur-pRF_rh_renamed_masked_cmap_${METHOD}.label.gii" \
			"$OUT_DIR2/sub-${i}_91k_intertask_Sac_rh_${METHOD}.shape.gii" -name Saccade -map 3;

		# Pursuit & Saccade
		wb_command -gifti-label-to-roi "$OUT_DIR2/sub-${i}_91k_intertask_Sac-Pur-pRF_lh_renamed_masked_cmap_${METHOD}.label.gii" \
			"$OUT_DIR2/sub-${i}_91k_intertask_Pur-Sac_lh_${METHOD}.shape.gii" -name Pursuit_and_Saccade -map 4 && \
		wb_command -gifti-label-to-roi "$OUT_DIR2/sub-${i}_91k_intertask_Sac-Pur-pRF_rh_renamed_masked_cmap_${METHOD}.label.gii" \
			"$OUT_DIR2/sub-${i}_91k_intertask_Pur-Sac_rh_${METHOD}.shape.gii" -name Pursuit_and_Saccade -map 4;

		# Vision
		wb_command -gifti-label-to-roi "$OUT_DIR2/sub-${i}_91k_intertask_Sac-Pur-pRF_lh_renamed_masked_cmap_${METHOD}.label.gii" \
			"$OUT_DIR2/sub-${i}_91k_intertask_pRF_lh_${METHOD}.shape.gii" -name Vision -map 5 && \
		wb_command -gifti-label-to-roi "$OUT_DIR2/sub-${i}_91k_intertask_Sac-Pur-pRF_rh_renamed_masked_cmap_${METHOD}.label.gii" \
			"$OUT_DIR2/sub-${i}_91k_intertask_pRF_rh_${METHOD}.shape.gii" -name Vision -map 5;

		# Vision & Pursuit
		wb_command -gifti-label-to-roi "$OUT_DIR2/sub-${i}_91k_intertask_Sac-Pur-pRF_lh_renamed_masked_cmap_${METHOD}.label.gii" \
			"$OUT_DIR2/sub-${i}_91k_intertask_Pur-pRF_lh_${METHOD}.shape.gii" -name Vision_and_Pursuit -map 6 && \
		wb_command -gifti-label-to-roi "$OUT_DIR2/sub-${i}_91k_intertask_Sac-Pur-pRF_rh_renamed_masked_cmap_${METHOD}.label.gii" \
			"$OUT_DIR2/sub-${i}_91k_intertask_Pur-pRF_rh_${METHOD}.shape.gii" -name Vision_and_Pursuit -map 6;

		# Vision & Saccade
		wb_command -gifti-label-to-roi "$OUT_DIR2/sub-${i}_91k_intertask_Sac-Pur-pRF_lh_renamed_masked_cmap_${METHOD}.label.gii" \
			"$OUT_DIR2/sub-${i}_91k_intertask_Sac-pRF_lh_${METHOD}.shape.gii" -name Vision_and_Saccade -map 7 && \
		wb_command -gifti-label-to-roi "$OUT_DIR2/sub-${i}_91k_intertask_Sac-Pur-pRF_rh_renamed_masked_cmap_${METHOD}.label.gii" \
			"$OUT_DIR2/sub-${i}_91k_intertask_Sac-pRF_rh_${METHOD}.shape.gii" -name Vision_and_Saccade -map 7;

		# Vision & Pursuit & Saccade
		wb_command -gifti-label-to-roi "$OUT_DIR2/sub-${i}_91k_intertask_Sac-Pur-pRF_lh_renamed_masked_cmap_${METHOD}.label.gii" \
			"$OUT_DIR2/sub-${i}_91k_intertask_Sac-Pur-pRF_lh_${METHOD}.shape.gii" -name Vision_and_Pursuit_and_Saccade -map 8 && \
		wb_command -gifti-label-to-roi "$OUT_DIR2/sub-${i}_91k_intertask_Sac-Pur-pRF_rh_renamed_masked_cmap_${METHOD}.label.gii" \
			"$OUT_DIR2/sub-${i}_91k_intertask_Sac-Pur-pRF_rh_${METHOD}.shape.gii" -name Vision_and_Pursuit_and_Saccade -map 8;

		### 6. Convert back to label files (we'll rename the label keys to make it nicer)
		wb_command -metric-label-import "$OUT_DIR2/sub-${i}_91k_intertask_Sac-Pur-pRF_lh_${METHOD}.shape.gii" \
			"$ATLAS/pRF-Sac-Pur_label_import.txt" "$OUT_DIR2/sub-${i}_91k_intertask_Sac-Pur-pRF_lh_${METHOD}.label.gii";
		wb_command -metric-label-import "$OUT_DIR2/sub-${i}_91k_intertask_Sac-Pur-pRF_rh_${METHOD}.shape.gii" \
			"$ATLAS/pRF-Sac-Pur_label_import.txt" "$OUT_DIR2/sub-${i}_91k_intertask_Sac-Pur-pRF_rh_${METHOD}.label.gii";
		
		### 7. Copy main outputs in the target directory
		cp "$OUT_DIR2/sub-${i}_91k_intertask_Sac-Pur-pRF_lh_${METHOD}.shape.gii" "$OUT_DIR3/sub-${i}_91k_intertask_Sac-Pur-pRF_lh_${METHOD}.shape.gii"
		cp "$OUT_DIR2/sub-${i}_91k_intertask_Sac-Pur-pRF_rh_${METHOD}.shape.gii" "$OUT_DIR3/sub-${i}_91k_intertask_Sac-Pur-pRF_rh_${METHOD}.shape.gii"

		### 8. Change permissions (only on this subject's seed and target output folders)
		chmod -Rf 771 "$TASK_RESULTS/sub-${i}/91k/rest/seed" "$OUT_DIR3" || true
		chgrp -Rf 327 "$TASK_RESULTS/sub-${i}/91k/rest/seed" "$OUT_DIR3" || true

	done