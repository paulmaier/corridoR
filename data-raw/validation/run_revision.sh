#!/bin/bash
# Analyses added in revision, on the landscapes of the original validation
# study (run_validation.sh), which are reused, not simulated again.
#   D. as scenario B, but the water layers at the meadows, which carry the
#      driver of migration direction, are measured with error (reliability
#      0.75, 0.5, 0.25 for today's value and for its projected change) or
#      left out (moisture and runoff; then snowpack too)
#   A-C with cross-validation by site in place of by pair
# A rerun of scenario B on the first landscape checks that the original
# results are reproduced.
# Usage (from the package root):
#   data-raw/validation/run_revision.sh <original output folder> <new output folder> [Rscript] [parallel jobs]
set -e
orig=$(cd "$1" && pwd); out=$(cd "$(dirname "$2")" && pwd)/$(basename "$2"); R=${3:-Rscript}; jobs=${4:-3}
mkdir -p "$out"
for scen in valleys valleys_warmer; do
  for d in "$orig/$scen"/rep*/; do
    r=$(basename "$d"); mkdir -p "$out/$scen/$r"
    for f in landscape.tif env_present.tif env_future.tif sites.gpkg lineage_tmrca.csv simulation_truth.rds example.str; do
      [ -e "$out/$scen/$r/$f" ] || cp "$d/$f" "$out/$scen/$r/"
    done
  done
done
job() {
  label=$1; scen=$2; seed=$3; shift 3
  d="$out/$scen/rep$(printf %03d "$seed")"
  env REUSE=1 "$@" "$R" data-raw/validation/run_replicate.R "$seed" "$d" "$scen" > "$d.$label.log" 2>&1 || echo "failed: $label $scen $seed"
}
export -f job; export out R
{
  echo "check valleys 1 RESIST=slope PATCHES=1 PATCH_SIZE=1500"
  for lvl in 0.75 0.5 0.25; do for s in $(seq 1 20); do
    echo "D_rel$lvl valleys $s RESIST=slope PATCHES=1 PATCH_SIZE=1500 SITE_REL=$lvl"; done; done
  for drop in moisture,runoff moisture,runoff,snowpack; do for s in $(seq 1 20); do
    echo "D_drop-${drop//,/-} valleys $s RESIST=slope PATCHES=1 PATCH_SIZE=1500 SITE_DROP=$drop"; done; done
  for s in $(seq 1 20); do
    echo "A_siteCV valleys $s RESIST=true CV_BLOCK=site"
    echo "B_siteCV valleys $s RESIST=slope PATCHES=1 PATCH_SIZE=1500 CV_BLOCK=site"
    echo "C_siteCV valleys_warmer $s RESIST=slope PATCHES=1 PATCH_SIZE=1500 CV_BLOCK=site"
  done
} | xargs -P "$jobs" -L 1 bash -c 'job "$@"' _
echo "all jobs finished"
