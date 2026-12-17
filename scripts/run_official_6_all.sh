#!/bin/bash

# official_6: every pipeline in sequence (serially: this machine does not allow parallel reads).
# official_6 uses the original cuts (python/cuts.py defaults). The optional first argument "new_cuts/" exists only for
# a future re-optimisation: it needs run_official_6_cut_optimization.sh and make_official_6_settings.py --new-cuts first.
SUB=${1:-}

if [ -z "$SUB" ]; then
    bash run_official_6_spill_off.sh
    bash run_official_6_multi_run.sh
fi
bash run_official_6_pipeline_wGIF.sh $SUB
bash run_official_6_pipeline_w133_29918.sh $SUB
bash run_official_6_pipeline_w133_31107.sh $SUB
