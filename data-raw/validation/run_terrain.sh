#!/bin/bash
# Terrain simulations added in revision: where do corridors help? The valleys
# landscapes of the validation study, analysed as in scenario B (slope-only
# resistance surface, moisture patches between meadows), with the terrain and
# the reach of gene flow varied:
#   terrain  open     the valleys landscape as before (ridges crossable
#                     anywhere, at a cost)
#            flat     relief cut to a tenth, the climate gradient kept
#            passes1  an impassable ridge between each of two pairs of
#                     valleys, crossed by one pass
#            passes4  the same ridges, crossed by four passes
#   reach    15 km    gene flow as before, pairs closer than 15 km
#            30 km    the cost scale of gene flow doubled, pairs closer than 30 km
# The same seed gives the same random draws in every terrain.
# Usage (from the package root):
#   data-raw/validation/run_terrain.sh <output folder> [Rscript] [parallel jobs] [replicates]
set -e
out=$(cd "$(dirname "$1")" && pwd)/$(basename "$1"); R=${2:-Rscript}; jobs=${3:-3}; reps=${4:-20}
mkdir -p "$out"
job() {
  terrain=$1; km=$2; seed=$3; kernel=$([ "$km" = 30 ] && echo 2 || echo 1)
  d="$out/${terrain}_${km}km/rep$(printf %03d "$seed")"; mkdir -p "$d"
  SIM_TERRAIN=$terrain SIM_KERNEL=$kernel PAIR_KM=$km RESIST=slope PATCHES=1 PATCH_SIZE=1500 \
    "$R" data-raw/validation/run_replicate.R "$seed" "$d" valleys > "$d.log" 2>&1 || echo "failed: $terrain $km $seed"
}
export -f job; export out R
for seed in $(seq 1 "$reps"); do for km in 15 30; do for t in open flat passes1 passes4; do
  echo "$t $km $seed"; done; done; done | xargs -P "$jobs" -n 3 bash -c 'job "$@"' _
"$R" data-raw/validation/summarise_terrain.R "$out"
