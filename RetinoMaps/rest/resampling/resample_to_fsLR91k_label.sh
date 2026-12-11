#!/bin/bash

# set -x   # uncomment to trace every command
set -euo pipefail

#####################################################
# Written by Marco Bedini (marco.bedini@univ-amu.fr)

# Goal: Resample intertask results from 170k to 91k (label resampling)
# Approach: only map 8 of the intertask results is kept (it holds label key 7,
# Vision_and_Pursuit_and_Saccade); it is converted to labels
# at 170k and resampled with -label-resample (no -largest): vertex weights are
# summed per label and the label with the largest sum wins (weighted vote),
# so the output keeps discrete values in the 1-7 range
# Set the resampling method with METHOD below; every resampled output is tagged with it
# Usage: checkout submit_resample_job.py in this folder
#####################################################

# Get the intertask results path
TASK_RESULTS="/scratch/mszinte/data/RetinoMaps/derivatives/pp_data"
NORMALIZATION="z-score"
PREPROC_LABEL="fmriprep_dct_${NORMALIZATION}"
ATLAS="/scratch/mszinte/data/RetinoMaps/derivatives/pp_data/atlas"

# Resampling method: "adap-bary" (ADAP_BARY_AREA, recommended when downsampling) or "bary" (BARYCENTRIC)
# Also used as the tag appended to every resampled output filename
METHOD="adap-bary"

if [[ "$METHOD" == "adap-bary" ]]; then
	RESAMPLE_METHOD="ADAP_BARY_AREA"
	AREA_L="-area-metrics $ATLAS/fsLR/tpl-fsLR_hemi-L_den-59k_desc-vaavg_midthickness.shape.gii $ATLAS/fsLR/tpl-fsLR_hemi-L_den-32k_desc-vaavg_midthickness.shape.gii"
	AREA_R="-area-metrics $ATLAS/fsLR/tpl-fsLR_hemi-R_den-59k_desc-vaavg_midthickness.shape.gii $ATLAS/fsLR/tpl-fsLR_hemi-R_den-32k_desc-vaavg_midthickness.shape.gii"
elif [[ "$METHOD" == "bary" ]]; then
	RESAMPLE_METHOD="BARYCENTRIC"
	AREA_L=""   # vertex areas are only used by ADAP_BARY_AREA
	AREA_R=""
else
	echo "Error: METHOD must be 'adap-bary' or 'bary' (got '$METHOD')"
	exit 1
fi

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

		### 2. Keep only map 8 (the one used downstream)
		wb_command -metric-merge "$OUT_DIR1/sub-${i}_170k_intertask_Sac-Pur-pRF_left_hemi_map-8.shape.gii" \
			-metric "$OUT_DIR1/sub-${i}_170k_intertask_Sac-Pur-pRF_left_hemi.shape.gii" -column 8;

		wb_command -metric-merge "$OUT_DIR1/sub-${i}_170k_intertask_Sac-Pur-pRF_right_hemi_map-8.shape.gii" \
			-metric "$OUT_DIR1/sub-${i}_170k_intertask_Sac-Pur-pRF_right_hemi.shape.gii" -column 8;

		### 3. Import the map 8 label at 170k (using Uriel's rgb convention)
		# Map 8 only contains key 7, so keep just that entry of the label list (name line + key/rgba line)
		grep -A 1 -x "Vision_and_Pursuit_and_Saccade" "$ATLAS/intertask_label_list.txt" \
			> "$OUT_DIR1/intertask_label_list_map-8.txt";

		wb_command -metric-label-import "$OUT_DIR1/sub-${i}_170k_intertask_Sac-Pur-pRF_left_hemi_map-8.shape.gii" \
			"$OUT_DIR1/intertask_label_list_map-8.txt" \
			"$OUT_DIR1/sub-${i}_170k_intertask_Sac-Pur-pRF_lh_renamed_cmap.label.gii" && \
		
		wb_command -metric-label-import "$OUT_DIR1/sub-${i}_170k_intertask_Sac-Pur-pRF_right_hemi_map-8.shape.gii" \
			"$OUT_DIR1/intertask_label_list_map-8.txt" \
			"$OUT_DIR1/sub-${i}_170k_intertask_Sac-Pur-pRF_rh_renamed_cmap.label.gii";

		### 4. Resample the labels from 170k to 91k (no -largest: weighted label vote)
		wb_command -label-resample \
			"$OUT_DIR1/sub-${i}_170k_intertask_Sac-Pur-pRF_lh_renamed_cmap.label.gii" \
			"$ATLAS/fsLR/tpl-fsLR_hemi-L_den-59k_sphere.surf.gii" \
			"$ATLAS/fsLR/tpl-fsLR_hemi-L_den-32k_sphere.surf.gii" \
			$RESAMPLE_METHOD \
			"$OUT_DIR2/sub-${i}_91k_intertask_Sac-Pur-pRF_lh_renamed_cmap_${METHOD}.label.gii" \
			$AREA_L;
			
		wb_command -label-resample \
			"$OUT_DIR1/sub-${i}_170k_intertask_Sac-Pur-pRF_rh_renamed_cmap.label.gii" \
			"$ATLAS/fsLR/tpl-fsLR_hemi-R_den-59k_sphere.surf.gii" \
			"$ATLAS/fsLR/tpl-fsLR_hemi-R_den-32k_sphere.surf.gii" \
			$RESAMPLE_METHOD \
			"$OUT_DIR2/sub-${i}_91k_intertask_Sac-Pur-pRF_rh_renamed_cmap_${METHOD}.label.gii" \
			$AREA_R;

		### 5. Mask the intertask results with the Glasser macro-regions
		wb_command -label-mask "$OUT_DIR2/sub-${i}_91k_intertask_Sac-Pur-pRF_lh_renamed_cmap_${METHOD}.label.gii" \
			"$ATLAS/mmp1/atlas-Glasser_space-fsLR_den-32k_filtered_ROIs_left_hemi.shape.gii" \
			"$OUT_DIR2/sub-${i}_91k_intertask_Sac-Pur-pRF_lh_renamed_masked_cmap_${METHOD}.label.gii";

		wb_command -label-mask "$OUT_DIR2/sub-${i}_91k_intertask_Sac-Pur-pRF_rh_renamed_cmap_${METHOD}.label.gii" \
			"$ATLAS/mmp1/atlas-Glasser_space-fsLR_den-32k_filtered_ROIs_right_hemi.shape.gii" \
			"$OUT_DIR2/sub-${i}_91k_intertask_Sac-Pur-pRF_rh_renamed_masked_cmap_${METHOD}.label.gii";

		### 6. Extract the Vision & Pursuit & Saccade ROI as a metric file
		# (single-map label file: -map 1 is the original map 8)

		# Vision & Pursuit & Saccade
		wb_command -gifti-label-to-roi "$OUT_DIR2/sub-${i}_91k_intertask_Sac-Pur-pRF_lh_renamed_masked_cmap_${METHOD}.label.gii" \
			"$OUT_DIR2/sub-${i}_91k_intertask_Sac-Pur-pRF_lh_${METHOD}.shape.gii" -name Vision_and_Pursuit_and_Saccade -map 1 && \
		wb_command -gifti-label-to-roi "$OUT_DIR2/sub-${i}_91k_intertask_Sac-Pur-pRF_rh_renamed_masked_cmap_${METHOD}.label.gii" \
			"$OUT_DIR2/sub-${i}_91k_intertask_Sac-Pur-pRF_rh_${METHOD}.shape.gii" -name Vision_and_Pursuit_and_Saccade -map 1;

		### 7. Convert back to label files (we'll rename the label keys to make it nicer)
		wb_command -metric-label-import "$OUT_DIR2/sub-${i}_91k_intertask_Sac-Pur-pRF_lh_${METHOD}.shape.gii" \
			"$ATLAS/pRF-Sac-Pur_label_import.txt" "$OUT_DIR2/sub-${i}_91k_intertask_Sac-Pur-pRF_lh_${METHOD}.label.gii";
		wb_command -metric-label-import "$OUT_DIR2/sub-${i}_91k_intertask_Sac-Pur-pRF_rh_${METHOD}.shape.gii" \
			"$ATLAS/pRF-Sac-Pur_label_import.txt" "$OUT_DIR2/sub-${i}_91k_intertask_Sac-Pur-pRF_rh_${METHOD}.label.gii";
		
		### 8. Copy main outputs in the target directory
		cp "$OUT_DIR2/sub-${i}_91k_intertask_Sac-Pur-pRF_lh_${METHOD}.shape.gii" "$OUT_DIR3/sub-${i}_91k_intertask_Sac-Pur-pRF_lh.shape.gii"
		cp "$OUT_DIR2/sub-${i}_91k_intertask_Sac-Pur-pRF_rh_${METHOD}.shape.gii" "$OUT_DIR3/sub-${i}_91k_intertask_Sac-Pur-pRF_rh.shape.gii"

		### 9. Change permissions (only on this subject's seed and target output folders)
		chmod -Rf 771 "$TASK_RESULTS/sub-${i}/91k/rest/seed" "$OUT_DIR3" || true
		chgrp -Rf 327 "$TASK_RESULTS/sub-${i}/91k/rest/seed" "$OUT_DIR3" || true

	done