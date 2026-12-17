#!/bin/bash

json_file=../analysis_settings/multi_run/official_5.json
python3 /exp/dune/app/users/dpullia/neutrino_search_selection/apps/multi_run_comparison.py -j $json_file
