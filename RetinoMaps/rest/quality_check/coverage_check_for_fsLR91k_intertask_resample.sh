#!/bin/bash

# set -x   # uncomment to trace every command
set -euo pipefail

#####################################################
# Written by Marco Bedini (marco.bedini@univ-amu.fr)

# Goal: Check how much of the map 8 intertask results (Vision_and_Pursuit_and_Saccade,
# value 7) survives the 170k -> 91k downsampling, and whether a coverage threshold
# lower than the majority vote (0.5) would keep more of it

# Approach: binarize map 8 at 170k, resample it WITHOUT -largest so that every 32k
# vertex gets the fraction of its area covered by the map (0-1), then count the
# 32k vertices above each threshold in THRESHOLDS, with and without the Glasser mask

# Note: label resampling (-label-resample, no -largest) behaves like threshold 0.5
# Outputs: per-subject maps in sub-XX/91k/rest/seed/coverage_check/ and one
# summary table for all subjects in coverage_check/coverage_summary_${METHOD}.tsv

# Usage: bash coverage_check_fsLR91k.sh [pp_data path]
#        (default /scratch/mszinte/data/RetinoMaps/derivatives/pp_data; pass your
#         mounted path to run it locally)
#####################################################

# Get the intertask results path
TASK_RESULTS="${1:-/scratch/mszinte/data/RetinoMaps/derivatives/pp_data}"
ATLAS="$TASK_RESULTS/atlas"

# Coverage thresholds to test (space-separated); 0.5 = majority vote, as in label resampling
THRESHOLDS="0 0.1 0.25 0.5"

# Resampling method: "adap-bary" (ADAP_BARY_AREA, recommended when downsampling) or "bary" (BARYCENTRIC)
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

# Group-level output: summary table + 59k surfaces for visualization
GROUP_DIR="$TASK_RESULTS/quality_check/coverage_check"
mkdir -p "$GROUP_DIR"
SUMMARY="$GROUP_DIR/coverage_summary_${METHOD}.tsv"

# Summary header: one count column per threshold, unmasked and Glasser-masked
HEADER="subject\themi\tn_vertices_170k\tmax_coverage_32k"
for t in $THRESHOLDS; do HEADER="$HEADER\tcov_gt_${t}"; done
for t in $THRESHOLDS; do HEADER="$HEADER\tcov_gt_${t}_masked"; done
HEADER="$HEADER\tlabel_pipeline_unmasked\tlabel_pipeline_masked"
echo -e "$HEADER" > "$SUMMARY"

	### 0. Make 59k surfaces (resampled from the 32k ones) to see the 170k maps on more than the sphere
	for H in L R; do
		for SURF in midthickness inflated veryinflated; do
			# Note: these templateflow surfaces are named den-32k_hemi-X (not hemi-X_den-32k)
			if [[ -f "$ATLAS/fsLR/tpl-fsLR_den-32k_hemi-${H}_${SURF}.surf.gii" ]]; then
				wb_command -surface-resample \
					"$ATLAS/fsLR/tpl-fsLR_den-32k_hemi-${H}_${SURF}.surf.gii" \
					"$ATLAS/fsLR/tpl-fsLR_hemi-${H}_den-32k_sphere.surf.gii" \
					"$ATLAS/fsLR/tpl-fsLR_hemi-${H}_den-59k_sphere.surf.gii" \
					BARYCENTRIC \
					"$GROUP_DIR/tpl-fsLR_hemi-${H}_den-59k_${SURF}_from-32k.surf.gii";
			else
				echo "  NOTE: no 32k ${SURF} surface for hemi-${H} in $ATLAS/fsLR, skipping"
			fi
		done
	done

	for i in 01 02 03 04 05 06 07 08 09 11 12 13 14 17 20 21 22 23 24 25;
	do

	# Input dirs (from resample_to_fsLR91k_label.sh) and output dir for every subject
	SRC_DIR="$TASK_RESULTS/sub-${i}/91k/rest/seed/source_170k"
	DST_DIR="$TASK_RESULTS/sub-${i}/91k/rest/seed/dest_91k"
	OUT_DIR="$TASK_RESULTS/sub-${i}/91k/rest/seed/coverage_check"
	mkdir -p "$OUT_DIR"

		for HEMI in left right; do

			if [[ "$HEMI" == "left" ]]; then H="L"; HS="lh"; AREA="$AREA_L"; else H="R"; HS="rh"; AREA="$AREA_R"; fi

			MAP8="$SRC_DIR/sub-${i}_170k_intertask_Sac-Pur-pRF_${HEMI}_hemi_map-8.shape.gii"
			MASK="$ATLAS/mmp1/atlas-Glasser_space-fsLR_den-32k_filtered_ROIs_${HEMI}_hemi.shape.gii"

			if [[ ! -f "$MAP8" ]]; then
				echo "  WARNING [sub-${i} ${HS}]: missing $MAP8 (run resample_to_fsLR91k_label.sh first), skipping"
				continue
			fi

			### 1. Binarize map 8 at 170k (value 7 -> 1)
			wb_command -metric-math "x == 7" \
				"$OUT_DIR/sub-${i}_170k_intertask_Sac-Pur-pRF_${HS}_map-8_bin.shape.gii" \
				-var x "$MAP8";

			### 2. Resample the binary map to 32k WITHOUT -largest: value = fraction of vertex area covered
			wb_command -metric-resample \
				"$OUT_DIR/sub-${i}_170k_intertask_Sac-Pur-pRF_${HS}_map-8_bin.shape.gii" \
				"$ATLAS/fsLR/tpl-fsLR_hemi-${H}_den-59k_sphere.surf.gii" \
				"$ATLAS/fsLR/tpl-fsLR_hemi-${H}_den-32k_sphere.surf.gii" \
				$RESAMPLE_METHOD \
				"$OUT_DIR/sub-${i}_91k_intertask_Sac-Pur-pRF_${HS}_coverage_${METHOD}.shape.gii" \
				$AREA;

			### 3. Threshold the coverage map (unmasked and Glasser-masked) for every threshold
			for t in $THRESHOLDS; do
				wb_command -metric-math "x > $t" \
					"$OUT_DIR/sub-${i}_91k_intertask_Sac-Pur-pRF_${HS}_coverage-gt-${t}_${METHOD}.shape.gii" \
					-var x "$OUT_DIR/sub-${i}_91k_intertask_Sac-Pur-pRF_${HS}_coverage_${METHOD}.shape.gii";

				wb_command -metric-math "(x > $t) * (m > 0)" \
					"$OUT_DIR/sub-${i}_91k_intertask_Sac-Pur-pRF_${HS}_coverage-gt-${t}_masked_${METHOD}.shape.gii" \
					-var x "$OUT_DIR/sub-${i}_91k_intertask_Sac-Pur-pRF_${HS}_coverage_${METHOD}.shape.gii" \
					-var m "$MASK";
			done

			### 4. Collect the counts for the summary table
			N170K=$(wb_command -metric-stats "$OUT_DIR/sub-${i}_170k_intertask_Sac-Pur-pRF_${HS}_map-8_bin.shape.gii" -reduce SUM)
			MAXCOV=$(wb_command -metric-stats "$OUT_DIR/sub-${i}_91k_intertask_Sac-Pur-pRF_${HS}_coverage_${METHOD}.shape.gii" -reduce MAX)
			ROW="sub-${i}\t${HS}\t${N170K}\t${MAXCOV}"

			for t in $THRESHOLDS; do
				ROW="$ROW\t$(wb_command -metric-stats "$OUT_DIR/sub-${i}_91k_intertask_Sac-Pur-pRF_${HS}_coverage-gt-${t}_${METHOD}.shape.gii" -reduce SUM)"
			done
			for t in $THRESHOLDS; do
				ROW="$ROW\t$(wb_command -metric-stats "$OUT_DIR/sub-${i}_91k_intertask_Sac-Pur-pRF_${HS}_coverage-gt-${t}_masked_${METHOD}.shape.gii" -reduce SUM)"
			done

			### 5. Compare with what the label resampling pipeline produced (NA if not run yet)
			LABEL_UNMASKED="$DST_DIR/sub-${i}_91k_intertask_Sac-Pur-pRF_${HS}_renamed_cmap_${METHOD}.label.gii"
			ROI_MASKED="$DST_DIR/sub-${i}_91k_intertask_Sac-Pur-pRF_${HS}_${METHOD}.shape.gii"

			if [[ -f "$LABEL_UNMASKED" ]]; then
				wb_command -gifti-label-to-roi "$LABEL_UNMASKED" \
					"$OUT_DIR/sub-${i}_91k_intertask_Sac-Pur-pRF_${HS}_label-roi-unmasked_${METHOD}.shape.gii" \
					-name Vision_and_Pursuit_and_Saccade;
				ROW="$ROW\t$(wb_command -metric-stats "$OUT_DIR/sub-${i}_91k_intertask_Sac-Pur-pRF_${HS}_label-roi-unmasked_${METHOD}.shape.gii" -reduce SUM)"
			else
				ROW="$ROW\tNA"
			fi

			if [[ -f "$ROI_MASKED" ]]; then
				ROW="$ROW\t$(wb_command -metric-stats "$ROI_MASKED" -reduce SUM)"
			else
				ROW="$ROW\tNA"
			fi

			echo -e "$ROW" >> "$SUMMARY"

		done

	### 6. Change permissions (only on this subject's coverage check folder)
	chmod -Rf 771 "$OUT_DIR" || true
	chgrp -Rf 327 "$OUT_DIR" || true

	done

chmod -Rf 771 "$GROUP_DIR" || true
chgrp -Rf 327 "$GROUP_DIR" || true

echo "Summary written to $SUMMARY"
column -t -s $'\t' "$SUMMARY" 2>/dev/null || cat "$SUMMARY"