#!/bin/bash

# official_6 cut optimisation: signal = MC wnp04 at wGIF++ POT, background = spill-off data of all official_6 runs.
# Not part of the official_6 analysis (original cuts only); kept for a possible re-optimisation. Original ranges, random start.
# Writes out/new_cuts/cut_optimization/official_6_wnp04_nsteps_<nsteps>/best_cut_thresholds.json; then generate the
# new_cuts/ JSONs with .claude/context/scripts/official_6_settings/make_official_6_settings.py --new-cuts.

# append to PYTHONPATH so emcee (installed under extra_libs) is importable
export PYTHONPATH=$PYTHONPATH:/exp/dune/app/users/dpullia/neutrino_search_selection/extra_libs/lib/python3.13/site-packages

json_file=../analysis_settings/cut_optimization/official_6_wnp04.json
python3 /exp/dune/app/users/dpullia/neutrino_search_selection/apps/cut_optimization.py -j $json_file
