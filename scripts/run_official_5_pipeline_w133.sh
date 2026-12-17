#!/bin/bash

# official_5 pipeline, w133 beam configuration (run 29918, MC w133). TPs are always low for w133: TP_RATE "all" only.
# Background = spill-off data of all official_5 runs. See .claude/context/official_5_settings.md.
# The MC steps (MC single run, mc_data, data_data and so significance) need "mother_folder_mc" / "mother_folder_run" filled first.

# optional first argument: settings subfolder, e.g. "new_cuts/" (default: the standard official_5 JSONs)
SUB=${1:-}

APPS=/exp/dune/app/users/dpullia/neutrino_search_selection/apps

# append to PYTHONPATH so emcee (installed under extra_libs) is importable
export PYTHONPATH=$PYTHONPATH:/exp/dune/app/users/dpullia/neutrino_search_selection/extra_libs/lib/python3.13/site-packages

json_file=../analysis_settings/single_run/${SUB}official_5_w133_spill_on.json
python3 $APPS/single_run.py -j $json_file
json_file=../analysis_settings/single_run/${SUB}official_5_MC_w133.json
python3 $APPS/single_run.py -j $json_file

json_file=../analysis_settings/mc_data/${SUB}official_5_w133.json
python3 $APPS/mc_data_comparison.py -j $json_file
json_file=../analysis_settings/mc_data/${SUB}official_5_w133_cuts_true.json
python3 $APPS/mc_data_comparison.py -j $json_file

json_file=../analysis_settings/data_data/${SUB}official_5_w133.json
python3 $APPS/data_data_comparison.py -j $json_file

json_file=../analysis_settings/significance_computation/${SUB}official_5_w133.json
python3 $APPS/significance_computation.py -j $json_file
