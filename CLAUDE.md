# neutrino_search_selection

DUNE ProtoDUNE-HD neutrino search and selection analysis framework. Reads ROOT ntuples produced by the LArSoft analyzer module, applies selection cuts, and produces diagnostic plots, LaTeX cut-flow tables and significances.

## Environment setup

**Always source the LCG environment before running any Python or shell scripts:**

```bash
source /cvmfs/sft.cern.ch/lcg/views/LCG_109/x86_64-el9-gcc15-opt/setup.sh
```

This provides Python 3.13, uproot, numpy, matplotlib, scipy and ROOT. It does **not** provide emcee: cut_optimization and significance_computation get it from `extra_libs/lib/python3.13/site-packages` (gitignored), which the pipeline scripts append to `PYTHONPATH`.

## Repository layout

```
apps/               Entry points, run as python3 <app> -j <json>
  single_run.py              One dataset (data run or MC): cut flow + plots
  mc_data_comparison.py      MC vs data
  data_data_comparison.py    Spill-on (signal) vs spill-off (background), with MC
  significance_computation.py  Significance of the selected excess (uses emcee)
  cut_optimization.py        MCMC cut optimisation (emcee); writes best_cut_thresholds.json
  multi_run_comparison.py    Per-run overlays / normalised comparisons

python/             Shared modules (apps add it to sys.path)
  cuts.py                    cut_thresholds + cuts / cuts_with_mc / cuts_single lists
  libs.py                    get_files(), load_from_folder(), apply_all_cuts*(), tables
  plotting.py                plot helpers (run_all_triple_hist*, ...)
  name_index_association.py  aggregate_dict, true_dict, full_reco_dict column maps

analysis_settings/  JSONs, one folder per app; named official_{5,6}_<beam config>
  <app>/new_cuts/            official_5 with re-optimised thresholds (cut_thresholds_file)
                             official_5 JSONs write to out/2026/ (archived production)
  2026/                      archive of pre-official_5 configs (gitignored)

scripts/            Run from inside scripts/ with bash
  run_official_6_all.sh      Full official_6 chain (spill-off, multi-run, all pipelines)
  run_official_6_*.sh        Single steps: spill_off, multi_run, cut_optimization,
                             pipeline_{wGIF, w133_29918, w133_31107}
  run_official_5_*.sh        Same for official_5 (pipelines accept "new_cuts/" as $1)
  make_official_6_settings.py  Generates the official_6 JSONs from the official_5 ones
  hadd_script.sh             Called by libs.get_files() when USE_COMBINED and combined.root is missing

out/                Analysis output (gitignored); only official_6 results at top level
  2026/                      archive: official_5 (incl. new_cuts), official_4 and older, past investigations
old/                Archive of retired code and backups (gitignored)
```

## Data model

Events are NumPy 2-D arrays (rows = events, columns = variables); column indices are in `name_index_association.py`:

- `aggregate_dict` — reconstructed aggregate tree (`ana/tree_aggregate`)
- `true_dict` — truth tree (`ana/tree_truth`)
- `full_reco_dict` — per-PFP reco tree (`ana/tree_reco`)

## Cut framework (`python/cuts.py`)

`cut_thresholds` is the source of truth for all threshold values. Three parallel cut lists implement the same cuts:

| List | Signature | Used by |
|------|-----------|---------|
| `cuts` | `(sig, bkg) → (idx_s, idx_b)` | mc_data_comparison, data_data_comparison |
| `cuts_with_mc` | `(sig, bkg, mc) → (idx_s, idx_b, idx_mc)` | data_data_comparison |
| `cuts_single` | `(sig,) → idx_s` | single_run, multi_run_comparison |

`cut_optimization.py` re-implements every cut itself (local `apply_all_cuts`, vectorised `compute_cut_mask`, `default_cut_thresholds`, `threshold_boundaries`). **A cut change must be made in all three lists and in cut_optimization.py.**

Cuts are applied sequentially in list order; `apply_all_cuts*` accept `skip_cut` for N−1 studies. A JSON may set `"cut_thresholds_file"` to override `cut_thresholds` (via `apply_cut_thresholds_override`).

Cuts, in order: `neutrino_pfp_in_slice`, `vertex_fiducial_volume` (vertexZ min, vertexY max), `daughter_particles` (numberOfPFParticles), `max_directionZ` (max of directionZ, directionZ2), `energy_first10cm`, `energy_fifth10cm`, `energy_fifteenth10cm`, `ROI_Z_size` (zROIEnd − zROIStart), `ROI_Z_starting_point_close_to_vertexZ` (|vertexZ − zROIStart × roi_z_scale_factor|), `Neutrino_Tail_Length_Density` (lengthOfMuonTrack / (zROIStart × roi_z_scale_factor)).

## Running analyses

```bash
cd scripts/
bash run_official_6_all.sh                 # everything for official_6
bash run_official_6_pipeline_wGIF.sh       # one beam configuration
bash run_official_5_pipeline_wGIF.sh new_cuts/   # official_5 with re-optimised cuts
```

Use `bash`, not `source`: the pipelines export `PYTHONPATH`. Run steps serially (no parallel reads on this machine).

## JSON parameter file structure

Blocks: `folders` (input dirs, output dir), `analysis` (`apply_cuts`, `nbins`, `TP_RATE`, ...), `timing`, plus mode blocks: `run` (single_run), `data` + `mc` (mc_data, cut_optimization), `signal` + `bkg` + `mc` (data_data; significance has `signal` + `bkg`), `runs` + `comparisons` (multi_run). Mode-block keys:
- `SPILL_STATUS`: `"on"` | `"off"` | `"all"`
- `GET_TRUTH`: bool
- `WEIGHT_MODE`: `"1hour"` | `"POT_1hour"` (`"none"` is broken in load_from_folder)
- `USE_COMBINED`: bool (runs hadd_script.sh if combined.root is missing)
- `TP_RATE`: `"all"` | `"low"` | `"high"` | `"mc"`
- `run_parameters.spill_{on|off|all}.{total_POT, total_time}`

cut_optimization and significance_computation add a `settings` block with emcee `nsteps`, `nwalkers`, `nburn`. significance_computation also needs `b_rate_limits`, `n_rate_limits`; cut_optimization optionally takes `skip_optimization`, `initial_position` (`"random"` | `"loosest"`), `min_mc_rate`, `min_bkg_events`, `threshold_boundaries`.

**Warning:** `get_files()` deletes (`os.remove`) any input file whose truth and reco event counts disagree, including a persistent `combined.root`.

## Key paths

- Input ntuples: `/pnfs/dune/persistent/users/dpullia/2027/official_{5,6}_*` (FNAL dCache)
- Output: `/exp/dune/app/users/dpullia/neutrino_search_selection/out/`
- TP monitor CSVs: `/exp/dune/app/users/dpullia/unblinding/all_beam_monitor_*.csv`

## Context notes

`.claude/context/` (gitignored) holds what the code doesn't say: production provenance (input folder → reco and analyzer workflows), reco and analyzer configurations, per-production settings, and conclusions of past investigations. Start at [.claude/context/README.md](.claude/context/README.md).
