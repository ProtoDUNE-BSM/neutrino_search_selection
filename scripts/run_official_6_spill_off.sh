#!/bin/bash

# official_6 spill-off data of all runs (29424, 29425, 29918, 31036, 31107): the background shared by both beam configurations.

json_file=../analysis_settings/single_run/official_6_spill_off.json
python3 /exp/dune/app/users/dpullia/neutrino_search_selection/apps/single_run.py -j $json_file
