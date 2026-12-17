#!/bin/bash

# official_6 pipeline, w133 beam configuration (run 29918 only, MC w133 at run 29918 POT; kept separate from the other w133 run). TPs are always low for w133: TP_RATE "all" only.
# Background = spill-off data of all official_6 runs. See .claude/context/official_6_settings.md.

# optional first argument: settings subfolder, e.g. "new_cuts/" (default: the standard official_6 JSONs)
SUB=${1:-}

APPS=/exp/dune/app/users/dpullia/neutrino_search_selection/apps

# append to PYTHONPATH so emcee (installed under extra_libs) is importable
export PYTHONPATH=$PYTHONPATH:/exp/dune/app/users/dpullia/neutrino_search_selection/extra_libs/lib/python3.13/site-packages

json_file=../analysis_settings/single_run/${SUB}official_6_w133_29918_spill_on.json
python3 $APPS/single_run.py -j $json_file
json_file=../analysis_settings/single_run/${SUB}official_6_MC_w133_29918.json
python3 $APPS/single_run.py -j $json_file

json_file=../analysis_settings/mc_data/${SUB}official_6_w133_29918.json
python3 $APPS/mc_data_comparison.py -j $json_file
json_file=../analysis_settings/mc_data/${SUB}official_6_w133_29918_cuts_true.json
python3 $APPS/mc_data_comparison.py -j $json_file

json_file=../analysis_settings/data_data/${SUB}official_6_w133_29918.json
python3 $APPS/data_data_comparison.py -j $json_file

json_file=../analysis_settings/significance_computation/${SUB}official_6_w133_29918.json
python3 $APPS/significance_computation.py -j $json_file
