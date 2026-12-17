import numpy as np
import matplotlib.pyplot as plt
import os
import sys
import glob
import argparse
import json


# import custom libs
sys.path.append(os.path.join(os.path.dirname(os.path.abspath(__file__)), "../python"))
from cuts import *
from libs import *
from name_index_association import *


parser = argparse.ArgumentParser(description='Overlay several data runs (no MC), area-normalised, with cut-flow per run.')
parser.add_argument('-j', type=str, help='the json file with the parameters')
parser.add_argument('--plot-format', type=str, choices=['png', 'pdf'], default=None, help='format of the saved plots (overrides "plot_format" in the json, default png)')
args = parser.parse_args()

# Load the parameters from the json file
with open(args.j) as f:
    parameters = json.load(f)
apply_cut_thresholds_override(parameters)

set_plot_format(args.plot_format or parameters.get("plot_format", "png"))

output_folder_base = parameters["folders"]["output_folder_base"].rstrip("/")
nbins = parameters["analysis"]["nbins"]
apply_cuts_list = parameters["analysis"]["apply_cuts"]
if not isinstance(apply_cuts_list, list):
    apply_cuts_list = [apply_cuts_list]

colors = plt.rcParams["axes.prop_cycle"].by_key()["color"]


# ------------------ LOAD -----------------------
# Each run is loaded once with both spill states; the comparisons select the spill status in memory.
def load_run(run):
    events = []
    for folder in run["folders"]:
        # only the leaf folders holding a combined.root: get_files would try to hadd any other folder
        leaves = sorted({os.path.dirname(p) for p in glob.glob(os.path.join(folder, "**", "combined.root"), recursive=True)})
        if len(leaves) == 0:
            print(f"Error: no combined.root under {folder}")
            sys.exit(1)
        for leaf in leaves:
            ev, _, _, _, _ = get_files(leaf, get_truth=False, get_full_array=False, use_combined=True)
            events.append(ev)
    events = np.concatenate(events)

    # inputs reconstructed twice give the same event twice: keep the first copy
    keys = np.stack([events[:, aggregate_dict["eventID"]], events[:, aggregate_dict["eventTimestamp"]]], axis=1)
    _, first_index = np.unique(keys, axis=0, return_index=True)
    first_index = np.sort(first_index)
    n_duplicates = len(events) - len(first_index)
    events = events[first_index]
    print(f"{run['label']}: {len(events)} events after removing {n_duplicates} duplicates")
    return events, n_duplicates


runs = {}
for run in parameters["runs"]:
    events, n_duplicates = load_run(run)
    runs[run["label"]] = {"events": events, "n_duplicates": n_duplicates}


def select_spill(events, spill_status):
    if spill_status == "on":
        return events[events[:, aggregate_dict["spillStatusFlag"]] == 1]
    elif spill_status == "off":
        return events[events[:, aggregate_dict["spillStatusFlag"]] == 0]
    elif spill_status == "all":
        return events
    print(f"Spill status not recognized: {spill_status}")
    sys.exit(1)


# ------------------ CUTS -----------------------
def apply_cuts_if_needed(events, apply_cuts, skip_cut=None):
    weights = np.ones(len(events))
    dummy_true = np.empty((0,))
    dummy_labels = np.zeros(len(events))
    dummy_filenames = np.zeros(len(events))
    if apply_cuts:
        events, _, _, _, _ = apply_all_cuts_single(events, weights, dummy_true, dummy_labels, dummy_filenames,
                                                   cuts=cuts_single, skip_cut=skip_cut)
        return events
    # same convention as run_all_triple_hist_single: only drop events with no neutrino PFP
    idx = dict(cuts_single)["neutrino_pfp_in_slice"](events)
    return events[idx]


def cut_flow(events):
    counts = [len(events)]
    for name in cuts_names:
        idx = dict(cuts_single)[name](events)
        events = events[idx]
        counts.append(len(events))
    return np.array(counts)


# ------------------ PLOTS -----------------------
roi_scale = cut_thresholds["roi_z_scale_factor"]
# (plot_name, xlabel, function of events, range, bins, N-1 cut skipped when cuts are applied)
variables = [
    ("energy_spectrum", "Energy (GeV)", lambda e: e[:, aggregate_dict["reconstructedEnergy"]], (0, 100), nbins, None),
    ("directionX_spectrum", "Direction X", lambda e: e[:, aggregate_dict["directionX"]], (-1, 1), nbins, "max_directionZ"),
    ("directionY_spectrum", "Direction Y", lambda e: e[:, aggregate_dict["directionY"]], (-1, 1), nbins, "max_directionZ"),
    ("directionZ_spectrum", "Direction Z", lambda e: e[:, aggregate_dict["directionZ"]], (-1, 1), nbins, "max_directionZ"),
    ("directionX2_spectrum", "Direction X2", lambda e: e[:, aggregate_dict["directionX2"]], (-1, 1), nbins, "max_directionZ"),
    ("directionY2_spectrum", "Direction Y2", lambda e: e[:, aggregate_dict["directionY2"]], (-1, 1), nbins, "max_directionZ"),
    ("directionZ2_spectrum", "Direction Z2", lambda e: e[:, aggregate_dict["directionZ2"]], (-1, 1), nbins, "max_directionZ"),
    ("max_directionZ_directionZ2_spectrum", "$\\cos(\\theta_{\\mathrm{beam}})_{\\mathrm{max}}$",
        lambda e: np.maximum(e[:, aggregate_dict["directionZ"]], e[:, aggregate_dict["directionZ2"]]), (-1, 1), nbins, "max_directionZ"),
    ("energyDepositedInFirst10cm_spectrum", "$C_{0-10}$ (MeV)", lambda e: e[:, aggregate_dict["energyDepositedInFirst10cm"]], (100, 100000), nbins, "energy_first10cm"),
    ("energyDepositedInFifth10cm_spectrum", "$C_{40-50}$ (MeV)", lambda e: e[:, aggregate_dict["energyDepositedInFifth10cm"]], (100, 100000), nbins, "energy_fifth10cm"),
    ("energyDepositedInFifteenth10cm_spectrum", "$C_{140-150}$ (MeV)", lambda e: e[:, aggregate_dict["energyDepositedInFifteenth10cm"]], (100, 100000), nbins, "energy_fifteenth10cm"),
    ("ROI_Z_size_spectrum", "ROI Size Z (cm)", lambda e: (e[:, aggregate_dict["zROIEnd"]] - e[:, aggregate_dict["zROIStart"]]) * roi_scale, (0, 460), nbins, "ROI_Z_size"),
    ("ROI_Z_start_spectrum", "ROI Z Start (scale units)", lambda e: e[:, aggregate_dict["zROIStart"]], (0, 100), nbins, "ROI_Z_starting_point_close_to_vertexZ"),
    ("vertex_ROI_distance_spectrum", "Distance (cm)", lambda e: np.abs(e[:, aggregate_dict["vertexZ"]] - e[:, aggregate_dict["zROIStart"]] * roi_scale), (0, 100), nbins, "ROI_Z_starting_point_close_to_vertexZ"),
    ("neutrino_tail_length_spectrum", "Length of Neutrino Tail (cm)", lambda e: e[:, aggregate_dict["lengthOfMuonTrack"]], (-2, 460), nbins, "Neutrino_Tail_Length_Density"),
    ("neutrino_tail_density_spectrum", "Tail Density", lambda e: e[:, aggregate_dict["lengthOfMuonTrack"]] / (e[:, aggregate_dict["zROIStart"]] * roi_scale), (0, 1), nbins, "Neutrino_Tail_Length_Density"),
    ("vertexX_spectrum", "Vertex X (cm)", lambda e: e[:, aggregate_dict["vertexX"]], (-400, 400), nbins, None),
    ("vertexY_spectrum", "Vertex Y (cm)", lambda e: e[:, aggregate_dict["vertexY"]], (0, 600), nbins, "vertex_fiducial_volume"),
    ("vertexZ_spectrum", "Vertex Z (cm)", lambda e: e[:, aggregate_dict["vertexZ"]], (0, 460), nbins, "vertex_fiducial_volume"),
    ("numberOfPFParticles_spectrum", "Number of PFParticles", lambda e: e[:, aggregate_dict["numberOfPFParticles"]], (0, 25), 25, "daughter_particles"),
    ("numberOfHitsInSlice_spectrum", "Number of Hits in Slice", lambda e: e[:, aggregate_dict["numberOfHitsInSlice"]], (0, 50000), 25, None),
]


def overlay_plot(values_per_run, plot_name, title, xlabel, range, bins, output_folder):
    # area-normalised histograms of each run, with the ratio to the first run below
    labels = list(values_per_run.keys())
    edges = np.linspace(range[0], range[1], bins + 1)
    centers = 0.5 * (edges[1:] + edges[:-1])
    fig, (ax, ax_ratio) = plt.subplots(2, 1, figsize=(9, 8), sharex=True, gridspec_kw={"height_ratios": [3, 1], "hspace": 0.05})

    shapes = {}
    for i, label in enumerate(labels):
        counts, _ = np.histogram(values_per_run[label], bins=edges)
        total = counts.sum()
        if total == 0:
            continue
        shapes[label] = (counts / total, np.sqrt(counts) / total)
        ax.stairs(shapes[label][0], edges, color=colors[i % len(colors)], label=f"{label} (N={total})")
        ax.errorbar(centers, shapes[label][0], yerr=shapes[label][1], fmt='none', ecolor=colors[i % len(colors)], capsize=2)

    reference = labels[0]
    chi2_lines = []
    if reference in shapes:
        ref_h, ref_e = shapes[reference]
        for i, label in enumerate(labels[1:], start=1):
            if label not in shapes:
                continue
            h, e = shapes[label]
            valid = ref_h > 0
            ratio = np.full_like(h, np.nan)
            ratio_err = np.full_like(h, np.nan)
            ratio[valid] = h[valid] / ref_h[valid]
            ratio_err[valid] = ratio[valid] * np.sqrt((e[valid] / np.where(h[valid] > 0, h[valid], 1)) ** 2 + (ref_e[valid] / ref_h[valid]) ** 2)
            ax_ratio.errorbar(centers, ratio, yerr=ratio_err, fmt='o', markersize=3, color=colors[i % len(colors)], capsize=2)
            # shape chi2 on bins populated in either run
            both = (e ** 2 + ref_e ** 2) > 0
            chi2 = np.sum((h[both] - ref_h[both]) ** 2 / (e[both] ** 2 + ref_e[both] ** 2))
            ndf = max(np.sum(both) - 1, 1)
            chi2_lines.append(f"{plot_name}: {label} vs {reference}: chi2/ndf = {chi2:.1f}/{ndf} = {chi2 / ndf:.2f}")
    ax_ratio.axhline(1, color="black", linewidth=1)
    ax_ratio.set_ylim(0, 2)
    ax_ratio.set_ylabel(f"Ratio to {reference}")
    ax_ratio.set_xlabel(xlabel)
    ax_ratio.grid()
    ax.set_ylabel("Fraction of events")
    ax.set_title(title)
    ax.legend()
    ax.grid()
    save_figure(os.path.join(output_folder, f"{plot_name}_normalized.png"))
    plt.close(fig)
    return chi2_lines


def write_cut_flow(counts_per_run, n_duplicates, output_folder, title):
    labels = list(counts_per_run.keys())
    row_names = ["Initial"] + [shorter_cut_names[i] if i < len(shorter_cut_names) else name for i, name in enumerate(cuts_names)]
    with open(os.path.join(output_folder, "cut_table_runs.txt"), "w") as f:
        # setup a latex table: N and cumulative efficiency per run
        f.write("\\begin{tabular}{|c|" + "c|" * len(labels) + "}\n")
        f.write("\\hline\n")
        f.write("Cut & " + " & ".join(labels) + " \\\\\n")
        f.write("\\hline\n")
        for index, row in enumerate(row_names):
            cells = []
            for label in labels:
                counts = counts_per_run[label]
                eff = 100 * counts[index] / counts[0] if counts[0] > 0 else 0
                cells.append(f"{counts[index]} ({eff:.3g}\\%)")
            f.write(f"{row} & " + " & ".join(cells) + " \\\\\n")
        f.write("\\hline\n")
        f.write("\\end{tabular}\n")
        f.write("% duplicates removed per run: " + ", ".join(f"{label}: {n_duplicates[label]}" for label in labels) + "\n")

    fig, ax = plt.subplots(figsize=(10, 6))
    x = np.arange(len(row_names))
    for i, label in enumerate(labels):
        counts = counts_per_run[label]
        eff = counts / counts[0] if counts[0] > 0 else np.zeros(len(counts))
        eff_err = np.sqrt(eff * (1 - eff) / counts[0]) if counts[0] > 0 else np.zeros(len(counts))
        ax.errorbar(x, eff, yerr=eff_err, fmt='o-', markersize=4, color=colors[i % len(colors)], capsize=2, label=label)
    ax.set_yscale("log")
    ax.set_xticks(x)
    ax.set_xticklabels(row_names, rotation=45, ha="right")
    ax.set_ylabel("Cumulative efficiency")
    ax.set_title(title)
    ax.legend()
    ax.grid()
    fig.tight_layout()
    save_figure(os.path.join(output_folder, "cut_flow_efficiency.png"))
    plt.close(fig)


# ------------------ COMPARISONS -----------------------
for comparison in parameters["comparisons"]:
    spill_status = comparison["SPILL_STATUS"]
    run_labels = comparison["runs"]
    spill_events = {label: select_spill(runs[label]["events"], spill_status) for label in run_labels}
    print(f"\n{comparison['name']} (spill {spill_status}): " + ", ".join(f"{label}: {len(ev)}" for label, ev in spill_events.items()))

    for apply_cuts in apply_cuts_list:
        output_folder = os.path.join(output_folder_base, f"{comparison['name']}_cuts_{apply_cuts}")
        os.makedirs(output_folder, exist_ok=True)

        chi2_lines = []
        for plot_name, xlabel, func, value_range, bins, skip_cut in variables:
            values_per_run = {label: func(apply_cuts_if_needed(ev, apply_cuts, skip_cut=skip_cut)) for label, ev in spill_events.items()}
            title = f"{comparison['label']}" + (f" (N$-$1)" if apply_cuts and skip_cut is not None else (" (all cuts)" if apply_cuts else ""))
            chi2_lines.extend(overlay_plot(values_per_run, plot_name, title, xlabel, value_range, bins, output_folder))
        with open(os.path.join(output_folder, "shape_chi2.txt"), "w") as f:
            f.write("\n".join(chi2_lines) + "\n")

        counts_per_run = {label: cut_flow(ev) for label, ev in spill_events.items()}
        write_cut_flow(counts_per_run, {label: runs[label]["n_duplicates"] for label in run_labels}, output_folder, comparison["label"])
        print(f"Saved {output_folder}")
