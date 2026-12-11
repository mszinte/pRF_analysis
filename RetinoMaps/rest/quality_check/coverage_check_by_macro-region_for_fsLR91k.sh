#!/bin/bash

# set -x   # uncomment to trace every command
set -euo pipefail

#####################################################
# Written by Marco Bedini (marco.bedini@univ-amu.fr)

# Goal: Same coverage check as coverage_check_fsLR91k.sh, but inside each MMP1
# macro-region (e.g., mPCS), using the masks of the masking step
# Approach: for every subject / hemi / region, report
#   - n_vertices_170k_approx : map 8 vertices at 170k inside the region (the 32k
#                              region mask is upsampled to 59k, nearest vertex)
#   - max_coverage_32k       : best fraction of a 32k vertex covered by map 8
#   - cov_gt_<t>             : 32k vertices with coverage above each threshold
#   - label_pipeline         : vertices of the label-resampled ROI (dest_91k) in
#                              the region = what the masking script gets
# Note: label resampling behaves like threshold 0.5
# Requires: resample_to_fsLR91k_label.sh and coverage_check_fsLR91k.sh outputs
# Usage: bash coverage_check_by_region_fsLR91k.sh [pp_data path]
#####################################################

# Get the paths
TASK_RESULTS="${1:-/scratch/mszinte/data/RetinoMaps/derivatives/pp_data}"
ATLAS="$TASK_RESULTS/atlas/fsLR"
MACRO="$TASK_RESULTS/atlas/mmp1/macro_regions"

# Macro-regions to check (as named in the masking script, without the lh_/rh_ prefix)
REGIONS="mPCS sPCS iPCS sIPS iIPS hMT+ VO LO V3AB V3 V2 V1"

# Coverage thresholds to test (space-separated); 0.5 = majority vote, as in label resampling
THRESHOLDS="0 0.1 0.25 0.5"

# Resampling method used by the coverage check / label resampling (output filename tag)
METHOD="adap-bary"

GROUP_DIR="$TASK_RESULTS/quality_check/coverage_check"
REGION_DIR="$GROUP_DIR/macro_regions_59k"
mkdir -p "$REGION_DIR"
SUMMARY="$GROUP_DIR/coverage_by_region_${METHOD}.tsv"

HEADER="subject\themi\tregion\tn_vertices_170k_approx\tmax_coverage_32k"
for t in $THRESHOLDS; do HEADER="$HEADER\tcov_gt_${t}"; done
HEADER="$HEADER\tlabel_pipeline"
echo -e "$HEADER" > "$SUMMARY"

	### 0. Upsample every region mask from 32k to 59k (nearest vertex) to count the 170k vertices inside it
	for HS in lh rh; do
		if [[ "$HS" == "lh" ]]; then H="L"; else H="R"; fi
		for region in $REGIONS; do
			wb_command -metric-resample \
				"$MACRO/atlas-Glasser_space-fsLR_den-32k_filtered_ROIs_discarded_${HS}_${region}.shape.gii" \
				"$ATLAS/tpl-fsLR_hemi-${H}_den-32k_sphere.surf.gii" \
				"$ATLAS/tpl-fsLR_hemi-${H}_den-59k_sphere.surf.gii" \
				BARYCENTRIC \
				"$REGION_DIR/atlas-Glasser_space-fsLR_den-59k_filtered_ROIs_discarded_${HS}_${region}.shape.gii" \
				-largest;
		done
	done

	for i in 01 02 03 04 05 06 07 08 09 11 12 13 14 17 20 21 22 23 24 25;
	do

	# Inputs from the coverage check and label resampling, scratch file for counts
	COV_DIR="$TASK_RESULTS/sub-${i}/91k/rest/seed/coverage_check"
	DST_DIR="$TASK_RESULTS/sub-${i}/91k/rest/seed/dest_91k"
	TMP="$COV_DIR/tmp_region_count.shape.gii"

		for HS in lh rh; do

			BIN_170K="$COV_DIR/sub-${i}_170k_intertask_Sac-Pur-pRF_${HS}_map-8_bin.shape.gii"
			COV_32K="$COV_DIR/sub-${i}_91k_intertask_Sac-Pur-pRF_${HS}_coverage_${METHOD}.shape.gii"
			ROI_LABEL="$DST_DIR/sub-${i}_91k_intertask_Sac-Pur-pRF_${HS}_${METHOD}.shape.gii"

			if [[ ! -f "$BIN_170K" || ! -f "$COV_32K" ]]; then
				echo "  WARNING [sub-${i} ${HS}]: missing coverage_check outputs (run coverage_check_fsLR91k.sh first), skipping"
				continue
			fi

			for region in $REGIONS; do

				MASK_32K="$MACRO/atlas-Glasser_space-fsLR_den-32k_filtered_ROIs_discarded_${HS}_${region}.shape.gii"
				MASK_59K="$REGION_DIR/atlas-Glasser_space-fsLR_den-59k_filtered_ROIs_discarded_${HS}_${region}.shape.gii"

				### 1. Map 8 vertices at 170k inside the region
				wb_command -metric-math "x * (m > 0)" "$TMP" -var x "$BIN_170K" -var m "$MASK_59K";
				N170K=$(wb_command -metric-stats "$TMP" -reduce SUM)

				### 2. Best coverage at 32k inside the region
				wb_command -metric-math "x * (m > 0)" "$TMP" -var x "$COV_32K" -var m "$MASK_32K";
				MAXCOV=$(wb_command -metric-stats "$TMP" -reduce MAX)

				ROW="sub-${i}\t${HS}\t${region}\t${N170K}\t${MAXCOV}"

				### 3. 32k vertices above each coverage threshold inside the region
				for t in $THRESHOLDS; do
					wb_command -metric-math "(x > $t) * (m > 0)" "$TMP" -var x "$COV_32K" -var m "$MASK_32K";
					ROW="$ROW\t$(wb_command -metric-stats "$TMP" -reduce SUM)"
				done

				### 4. What the label resampling pipeline keeps inside the region (NA if not run yet)
				if [[ -f "$ROI_LABEL" ]]; then
					wb_command -metric-math "(x > 0) * (m > 0)" "$TMP" -var x "$ROI_LABEL" -var m "$MASK_32K";
					ROW="$ROW\t$(wb_command -metric-stats "$TMP" -reduce SUM)"
				else
					ROW="$ROW\tNA"
				fi

				echo -e "$ROW" >> "$SUMMARY"

			done
		done

	rm -f "$TMP"

	### 5. Change permissions (only on this subject's coverage check folder)
	chmod -Rf 771 "$COV_DIR" || true
	chgrp -Rf 327 "$COV_DIR" || true

	done

chmod -Rf 771 "$GROUP_DIR" || true
chgrp -Rf 327 "$GROUP_DIR" || true

echo "Summary written to $SUMMARY"
echo "mPCS rows:"
{ head -n 1 "$SUMMARY"; awk -F '\t' '$3 == "mPCS"' "$SUMMARY"; } | { column -t -s $'\t' 2>/dev/null || cat; }