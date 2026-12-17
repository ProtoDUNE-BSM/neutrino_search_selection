"""Generate the official_6 analysis_settings JSONs from the official_5 ones.

Each official_5 JSON is used as a template: folder lists are replaced by the
official_6 workflows, the official_5 run-parameter numbers are mapped to the
official_6 ones, and "official_5" names become "official_6". The w133 templates
are instantiated once per w133 run (29918, 31107), which are kept separate.

official_6 uses the original (cuts.py default) cuts only. The new_cuts/ copies, which read
out/new_cuts/cut_optimization/official_6_wnp04_nsteps_5000/best_cut_thresholds.json, are written
only with --new-cuts, after a new official_6 optimisation.

Run from the repo root: python3 scripts/make_official_6_settings.py [--new-cuts]
"""
import json
import os
import sys

REPO = "/exp/dune/app/users/dpullia/neutrino_search_selection"
SETTINGS = os.path.join(REPO, "analysis_settings")
PNFS = "/pnfs/dune/persistent/users/dpullia/2027"

# run: (POT, runtime h, duty-cycle h, workflow)
RUNS = {
    29424: (1.9424e16, 28.0480, 7.6400, 24157),
    29425: (2.1166e16, 33.1793, 8.8987, 24158),
    29918: (3.4738e16, 57.8593, 15.2760, 24159),
    31036: (0.0, 14.9960, 0.0, 24160),
    31107: (3.5627e16, 62.6143, 15.5640, 24161),
}
W133_RUNS = [29918, 31107]
BKG_RUNS = [29424, 29425, 29918, 31036, 31107]
WGIF_RUNS = [29424, 29425]

MC = {
    "w133": [f"{PNFS}/official_6_MC_w133/fnal/{wf}" for wf in (24162, 24163)],
    "wnp04": [f"{PNFS}/official_6_MC_wnp04/fnal/{wf}" for wf in (24164, 24165)],
}


def folder(run):
    return f"{PNFS}/official_6_{run}/fnal/{RUNS[run][3]}"


def totals(runs):
    pot = sum(RUNS[r][0] for r in runs)
    t_all = round(sum(RUNS[r][1] for r in runs), 4)
    t_on = round(sum(RUNS[r][2] for r in runs), 4)
    return float(f"{pot:.6g}"), t_on, round(t_all - t_on, 4), t_all


# official_5 template values -> official_6 values (POT, on, off, all)
O5_BKG = (7.5328e16, 31.8147, 102.2679, 134.0826)
O5_W133 = (3.4738e16, 15.276, 42.5833, 57.8593)
O5_BKG_FOLDERS = ["23823", "23824", "23816", "23825"]


def classify(folders):
    """Map an official_5 folder list to its official_6 replacement role."""
    wfs = [f.rstrip("/").split("/")[-1] for f in folders]
    if wfs == O5_BKG_FOLDERS:
        return "bkg"
    if wfs == ["23823", "23824"]:
        return "wgif"
    if wfs == ["23816"]:
        return "w133_run"
    if wfs == ["23929", "23930"]:
        return "mc_w133"
    if wfs == ["23931", "23932"]:
        return "mc_wnp04"
    raise ValueError(f"unknown folder list {folders}")


def convert(obj, run, number_map):
    if isinstance(obj, dict):
        out = {}
        for k, v in obj.items():
            if k.startswith("mother_folder"):
                role = classify(v)
                out[k] = {
                    "bkg": [folder(r) for r in BKG_RUNS],
                    "wgif": [folder(r) for r in WGIF_RUNS],
                    "w133_run": [folder(run)] if run else None,
                    "mc_w133": MC["w133"],
                    "mc_wnp04": MC["wnp04"],
                }[role]
                assert out[k] is not None, "w133 data folder in a non-w133 template"
            else:
                out[k] = convert(v, run, number_map)
        return out
    if isinstance(obj, list):
        return [convert(v, run, number_map) for v in obj]
    if isinstance(obj, str):
        if run:
            obj = obj.replace("official_5_MC_w133", f"official_6_MC_w133_{run}")
            obj = obj.replace("official_5_w133", f"official_6_w133_{run}")
            if obj == "On spill data (w133)":
                obj = f"On spill data (w133, run {run})"
            elif obj == "MC Neutrinos (w133)":
                obj = f"MC Neutrinos (w133, run {run} POT)"
        # official_5 outputs are archived under out/2026/; official_6 writes to the main out/
        obj = obj.replace("/out/2026/", "/out/")
        return obj.replace("official_5", "official_6")
    if isinstance(obj, (int, float)) and not isinstance(obj, bool):
        for old, new in number_map.items():
            if obj != 0 and abs(obj - old) <= 1e-9 * abs(old):
                return new
        return obj
    return obj


def number_map(run):
    m = dict(zip(O5_BKG, totals(BKG_RUNS)))
    if run:
        m.update(zip(O5_W133, totals([run])))
    return m


def check(obj, run):
    """No official_5 path or official_5-only number may survive."""
    text = json.dumps(obj)
    assert "official_5" not in text, text
    assert "/out/2026/" not in text, text
    leftovers = [old for old, new in number_map(run).items() if old != new]
    def walk(o):
        if isinstance(o, dict):
            for v in o.values():
                walk(v)
        elif isinstance(o, list):
            for v in o:
                walk(v)
        elif isinstance(o, float):
            assert all(abs(o - x) > 1e-9 * abs(x) for x in leftovers), o
    walk(obj)


TEMPLATES = {
    "single_run": ["official_5_spill_off", "official_5_wGIF_spill_on", "official_5_MC_wnp04",
                   "official_5_w133_spill_on", "official_5_MC_w133"],
    "mc_data": ["official_5_wGIF", "official_5_wGIF_cuts_true", "official_5_w133", "official_5_w133_cuts_true"],
    "data_data": ["official_5_wGIF", "official_5_wGIF_high", "official_5_wGIF_low", "official_5_w133"],
    "significance_computation": ["official_5_wGIF", "official_5_wGIF_low", "official_5_w133"],
    "cut_optimization": ["official_5_wnp04"],
}
NEW_CUTS = {
    "single_run": ["official_5_wGIF_spill_on", "official_5_MC_wnp04", "official_5_w133_spill_on", "official_5_MC_w133"],
    "mc_data": ["official_5_wGIF", "official_5_wGIF_cuts_true", "official_5_w133", "official_5_w133_cuts_true"],
    "data_data": ["official_5_wGIF", "official_5_wGIF_high", "official_5_wGIF_low", "official_5_w133"],
    "significance_computation": ["official_5_wGIF", "official_5_wGIF_low", "official_5_w133"],
}


def generate(mode, name, sub):
    with open(os.path.join(SETTINGS, mode, sub, name + ".json")) as f:
        tmpl = json.load(f)
    runs = W133_RUNS if "w133" in name else [None]
    for run in runs:
        new = convert(tmpl, run, number_map(run))
        check(new, run)
        if mode == "cut_optimization":
            # widened ranges and loosest start were official_5 workarounds for its biased MC
            for key in ("initial_position", "threshold_boundaries"):
                new["settings"].pop(key, None)
        out_name = convert(name, run, {})
        path = os.path.join(SETTINGS, mode, sub, out_name + ".json")
        with open(path, "w") as f:
            json.dump(new, f, indent=4)
            f.write("\n")
        print(path)


for mode, names in TEMPLATES.items():
    for name in names:
        generate(mode, name, "")
if "--new-cuts" in sys.argv:
    for mode, names in NEW_CUTS.items():
        for name in names:
            generate(mode, name, "new_cuts")

print("background (all runs):", totals(BKG_RUNS))
print("wGIF++:", totals(WGIF_RUNS))
for r in W133_RUNS:
    print(f"w133 {r}:", totals([r]))
