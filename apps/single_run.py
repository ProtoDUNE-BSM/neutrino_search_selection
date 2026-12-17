import numpy as np
import matplotlib.pyplot as plt
import os
import sys
import uproot
import argparse
import json
import csv
from scipy import stats


# import custom libs
sys.path.append("../python")
from cuts import *
from plotting import *
from libs import *
from name_index_association import *


parser = argparse.ArgumentParser(description='Process some integers.')
parser.add_argument('-j', type=str, help='the json file with the parameters')
parser.add_argument('--plot-format', type=str, choices=['png', 'pdf'], default=None, help='format of the saved plots (overrides "plot_format" in the json, default png)')
args = parser.parse_args()

# Load the parameters from the json file
with open(args.j) as f:
    parameters = json.load(f)
apply_cut_thresholds_override(parameters)

set_plot_format(args.plot_format or parameters.get("plot_format", "png"))


events_target = parameters["events_target"] if "events_target" in parameters else None

output_folder_base = parameters["folders"]["output_folder_base"]
if output_folder_base[-1] == "/":
    output_folder_base = output_folder_base[:-1]
output_folder_base = output_folder_base + "_TP_"+parameters["analysis"]["TP_RATE"]+"_cuts_"+str(parameters["analysis"]["apply_cuts"])+"_spill_"+parameters["run"]["SPILL_STATUS"]

output_folder_normalized = output_folder_base+"/output_test_normalized/"
output_folder_absolute = output_folder_base+"/output_test_absolute/"
output_folder_1hour = output_folder_base+"/output_test_1hour/"
output_folder_full_time = output_folder_base+"/output_test_full_time/"

if not os.path.exists(output_folder_base):
    os.makedirs(output_folder_base)
if not os.path.exists(output_folder_normalized):
    os.makedirs(output_folder_normalized)
if not os.path.exists(output_folder_absolute):
    os.makedirs(output_folder_absolute)
if not os.path.exists(output_folder_1hour):
    os.makedirs(output_folder_1hour)
if not os.path.exists(output_folder_full_time):
    os.makedirs(output_folder_full_time)

run_events, run_true_events, run_full_events, run_weights, run_labels, run_filenames = load_from_folder(  parameters["folders"]["mother_folder_run"], 
                                                                                                    get_truth=parameters["run"]["GET_TRUTH"], 
                                                                                                    get_full_array=False, 
                                                                                                    use_combined=parameters["run"]["USE_COMBINED"], 
                                                                                                    weights_mode=parameters["run"]["WEIGHT_MODE"], 
                                                                                                    parameters=parameters["run"],
                                                                                                    spill_status=parameters["run"]["SPILL_STATUS"],
                                                                                                    timing=parameters["timing"])

if parameters["run"]["TP_RATE"] == "mc":
    print('------------')
    print(f"Before TA cut we have: {np.sum(run_weights)} per hour")
    print("TA cut:")
    # Apply the trigger activity cut
    print(len(run_events), len(run_weights), len(run_true_events), len(run_labels))
    print(f"run events: {np.sum(run_weights)}")

    index_run = np.where(run_true_events[:, true_dict["triggerActivityFlag"]] == 1)[0]
    print(f"Activity flag: {run_true_events[:, true_dict['triggerActivityFlag']].sum()} / {len(run_true_events)}")
    print(f"Index run: {len(index_run)}")

    run_events = run_events[index_run]
    run_weights = run_weights[index_run]
    run_true_events = run_true_events[index_run]
    run_labels = run_labels[index_run]
    run_filenames = [run_filenames[i] for i in index_run]
    print(f"After TA cut we have: {np.sum(run_weights)} per hour")


print(f"Events: {len(run_events)}, Weights: {len(run_weights)}, True events: {len(run_true_events)}, Labels: {len(run_labels)}, Filenames: {len(run_filenames)}")

# spillStatusFlag
print((f"Spill on files: {len(run_events[:, aggregate_dict['spillStatusFlag'] == 1])}"))
print((f"Spill off files: {len(run_events[:, aggregate_dict['spillStatusFlag'] == 0])}"))

# ------------------ PLOTS -----------------------
run_tp_rate = parameters["run"]["TP_RATE"]
if run_tp_rate == "all":
    total_time_with_correct_tps_on = parameters["timing"]["total_time_all_tp_rate"]
elif run_tp_rate == "high":
    total_time_with_correct_tps_on = parameters["timing"]["total_time_high_tp_rate"]
elif run_tp_rate == "low":
    total_time_with_correct_tps_on = parameters["timing"]["total_time_low_tp_rate"]
elif run_tp_rate == "mc":
    total_time_with_correct_tps_on = parameters["run"]["run_parameters"]["spill_on"]["total_time"]
else:
    print(f"Unknown TP_RATE: {run_tp_rate}. Exiting.")
    sys.exit(1)

run_all_triple_hist_single(
    run_events, run_weights,
    output_folder_base=output_folder_base,
    label_sig=parameters["run"]["label"],
    nbins=parameters["analysis"]["nbins"],
    spill_status = f"{parameters['run']['SPILL_STATUS']}",
    apply_cuts=parameters["analysis"]["apply_cuts"],
    cuts=cuts_single,
    total_time_with_correct_tps_on=total_time_with_correct_tps_on
    )


# -----------------------------------------
# ------------------ Save hist value to file -----------------------
run_events_orig = run_events.copy()
run_weights_orig = run_weights.copy()
run_true_events_orig = run_true_events.copy()
run_filenames_orig = run_filenames.copy()
run_labels_orig = run_labels.copy()

run_remaining_events = []

run_ev, run_w, run_true, run_lab, run_fnames = apply_all_cuts_single(
    run_events_orig, run_weights_orig, run_true_events_orig, run_labels_orig, run_filenames_orig,
    cuts=cuts_single, skip_cut="max_directionZ"
)

hist, bin = np.histogram(np.maximum(
            run_ev[:, aggregate_dict["directionZ"]],
            run_ev[:, aggregate_dict["directionZ2"]]
        ), bins=parameters["analysis"]["nbins"], range=(-1,1), weights=run_w)
np.savetxt(os.path.join(output_folder_base, "run_max_directionZ_hist.txt"), hist)

hist, bin = np.histogram(np.maximum(
            run_ev[:, aggregate_dict["directionZ"]],
            run_ev[:, aggregate_dict["directionZ2"]]
        ), bins=parameters["analysis"]["nbins"], range=(-1,1))
np.savetxt(os.path.join(output_folder_base, "run_max_directionZ_hist_absolute.txt"), hist)



# ----------------------------------------------
# Apply cuts in order, save the results in a latex table
create_table_cuts_single(  run_events_orig, run_weights_orig, run_true_events_orig, run_labels_orig, run_filenames_orig,
                    cuts_names=cuts_names, skip_cut=None, output_folder=output_folder_base, events_target = events_target
)

# ----------------------------------------------
# Apply cuts in order, save the results in a latex table
dump_information_events_single(  run_events_orig, run_weights_orig, run_true_events_orig, run_labels_orig, run_filenames_orig,
                    cuts_names=cuts_names, skip_cut=None, output_folder=output_folder_base, events_target = events_target
)

# ----------------------------------------------
# Apply all cuts once (reused below for the vertex-X sign check and, for MC, the vertex resolution plots)
run_ev_cut, run_w_cut, run_true_cut, run_lab_cut, run_fnames_cut = apply_all_cuts_single(
    run_events_orig, run_weights_orig, run_true_events_orig, run_labels_orig, run_filenames_orig,
    cuts=cuts_single, skip_cut=None
)

# ----------------------------------------------
# Vertex X sign check: reco X sign is trustworthy even when the reco X value itself is not.
reco_vertex_x_before = run_events_orig[:, aggregate_dict["vertexX"]]
n_pos_reco_before = int(np.sum(reco_vertex_x_before > 0))
n_neg_reco_before = int(np.sum(reco_vertex_x_before < 0))
w_pos_reco_before = float(np.sum(run_weights_orig[reco_vertex_x_before > 0]))
w_neg_reco_before = float(np.sum(run_weights_orig[reco_vertex_x_before < 0]))

reco_vertex_x = run_ev_cut[:, aggregate_dict["vertexX"]]
n_pos_reco = int(np.sum(reco_vertex_x > 0))
n_neg_reco = int(np.sum(reco_vertex_x < 0))
w_pos_reco = float(np.sum(run_w_cut[reco_vertex_x > 0]))
w_neg_reco = float(np.sum(run_w_cut[reco_vertex_x < 0]))

with open(os.path.join(output_folder_base, "vertex_x_sign_counts.txt"), "w") as f:
    f.write(f"Before selection - Reco vertex X > 0: {n_pos_reco_before} events (weighted: {w_pos_reco_before})\n")
    f.write(f"Before selection - Reco vertex X < 0: {n_neg_reco_before} events (weighted: {w_neg_reco_before})\n")
    f.write(f"After selection - Reco vertex X > 0: {n_pos_reco} events (weighted: {w_pos_reco})\n")
    f.write(f"After selection - Reco vertex X < 0: {n_neg_reco} events (weighted: {w_neg_reco})\n")

    if len(run_true_events_orig) > 0 and len(run_true_cut) > 0:
        true_vertex_x_before = run_true_events_orig[:, true_dict["vertexX"]]
        n_pos_true_before = int(np.sum(true_vertex_x_before > 0))
        n_neg_true_before = int(np.sum(true_vertex_x_before < 0))
        w_pos_true_before = float(np.sum(run_weights_orig[true_vertex_x_before > 0]))
        w_neg_true_before = float(np.sum(run_weights_orig[true_vertex_x_before < 0]))

        true_vertex_x = run_true_cut[:, true_dict["vertexX"]]
        n_pos_true = int(np.sum(true_vertex_x > 0))
        n_neg_true = int(np.sum(true_vertex_x < 0))
        w_pos_true = float(np.sum(run_w_cut[true_vertex_x > 0]))
        w_neg_true = float(np.sum(run_w_cut[true_vertex_x < 0]))

        f.write(f"Before selection - True vertex X > 0: {n_pos_true_before} events (weighted: {w_pos_true_before})\n")
        f.write(f"Before selection - True vertex X < 0: {n_neg_true_before} events (weighted: {w_neg_true_before})\n")
        f.write(f"After selection - True vertex X > 0: {n_pos_true} events (weighted: {w_pos_true})\n")
        f.write(f"After selection - True vertex X < 0: {n_neg_true} events (weighted: {w_neg_true})\n")

# ----------------------------------------------
# MC vertex resolution plots (only when truth info is available)
if len(run_true_events_orig) > 0:
    if len(run_ev_cut) > 0:
        label = parameters["run"]["label"]
        nbins = parameters["analysis"]["nbins"]

        dx = run_ev_cut[:, aggregate_dict["vertexX"]] - run_true_cut[:, true_dict["vertexX"]]
        dy = run_ev_cut[:, aggregate_dict["vertexY"]] - run_true_cut[:, true_dict["vertexY"]]
        dz = run_ev_cut[:, aggregate_dict["vertexZ"]] - run_true_cut[:, true_dict["vertexZ"]]
        dist3d = np.sqrt(dx**2 + dy**2 + dz**2)

        fig, axes = plt.subplots(2, 2, figsize=(12, 10))

        axes[0, 0].hist(dx, bins=nbins, range=(-15, 15), weights=run_w_cut/np.sum(run_w_cut), color="orange", alpha=0.7)
        axes[0, 0].set_xlabel("Reco - True Vertex X [cm]")
        axes[0, 0].set_ylabel("Counts")
        axes[0, 0].set_title("Vertex X Residual")
        axes[0, 0].grid(alpha=0.5)

        axes[0, 1].hist(dy, bins=nbins, range=(-15, 15), weights=run_w_cut/np.sum(run_w_cut), color="orange", alpha=0.7)
        axes[0, 1].set_xlabel("Reco - True Vertex Y [cm]")
        axes[0, 1].set_ylabel("Counts")
        axes[0, 1].set_title("Vertex Y Residual")
        axes[0, 1].grid(alpha=0.5)

        axes[1, 0].hist(dz, bins=nbins, range=(-15, 15), weights=run_w_cut/np.sum(run_w_cut), color="orange", alpha=0.7)
        axes[1, 0].set_xlabel("Reco - True Vertex Z [cm]")
        axes[1, 0].set_ylabel("Counts")
        axes[1, 0].set_title("Vertex Z Residual")
        axes[1, 0].grid(alpha=0.5)

        axes[1, 1].hist(dist3d, bins=nbins, range=(0, 25), weights=run_w_cut/np.sum(run_w_cut), color="orange", alpha=0.7)
        axes[1, 1].set_xlabel("3D Distance [cm]")
        axes[1, 1].set_ylabel("Counts")
        axes[1, 1].set_title("3D Reco-True Vertex Distance")
        axes[1, 1].grid(alpha=0.5)

        plt.suptitle(f"{label}: Vertex Resolution (all cuts applied)", fontsize=14)
        plt.tight_layout()
        save_figure(os.path.join(output_folder_base, "mc_vertex_resolution.png"))
        plt.close()
        print(f"Saved mc_vertex_resolution.png with {len(run_ev_cut)} events passing all cuts.")

# ----------------------------------------------
# MC truth distributions: true vertex, true direction and true energy, before and after all cuts
if len(run_true_events_orig) > 0:
    label = parameters["run"]["label"]
    nbins = parameters["analysis"]["nbins"]

    def true_direction(true_events):
        p = true_events[:, [true_dict["momentumX"], true_dict["momentumY"], true_dict["momentumZ"]]]
        p_norm = np.linalg.norm(p, axis=1, keepdims=True)
        return p / np.where(p_norm > 0, p_norm, 1)

    dir_before = true_direction(run_true_events_orig)
    dir_after = true_direction(run_true_cut) if len(run_true_cut) > 0 else np.empty((0, 3))

    # (name, before, after, range, xlabel); direction ranges come from the data since the beam is almost along +Z
    true_plots = {
        "mc_true_vertex.png": [
            ("Vertex X", run_true_events_orig[:, true_dict["vertexX"]], run_true_cut[:, true_dict["vertexX"]] if len(run_true_cut) > 0 else [], (-360, 360), "True Vertex X [cm]"),
            ("Vertex Y", run_true_events_orig[:, true_dict["vertexY"]], run_true_cut[:, true_dict["vertexY"]] if len(run_true_cut) > 0 else [], (0, 610), "True Vertex Y [cm]"),
            ("Vertex Z", run_true_events_orig[:, true_dict["vertexZ"]], run_true_cut[:, true_dict["vertexZ"]] if len(run_true_cut) > 0 else [], (0, 470), "True Vertex Z [cm]"),
        ],
        "mc_true_direction.png": [
            (f"Direction {c}", dir_before[:, i], dir_after[:, i], tuple(np.percentile(dir_before[:, i], [0.1, 99.9])), f"True Direction {c}")
            for i, c in enumerate(["X", "Y", "Z"])
        ],
        "mc_true_energy.png": [
            ("Energy", run_true_events_orig[:, true_dict["energy"]], run_true_cut[:, true_dict["energy"]] if len(run_true_cut) > 0 else [], (0, 200), "True Neutrino Energy [GeV]"),
        ],
    }

    for plot_file, panels in true_plots.items():
        fig, axes = plt.subplots(1, len(panels), figsize=(6 * len(panels), 5), squeeze=False)
        for ax, (name, before, after, hist_range, xlabel) in zip(axes[0], panels):
            ax.hist(before, bins=nbins, range=hist_range, weights=run_weights_orig/np.sum(run_weights_orig), color="orange", alpha=0.5, label="Before cuts")
            if len(after) > 0:
                ax.hist(after, bins=nbins, range=hist_range, weights=run_w_cut/np.sum(run_w_cut), histtype="step", color="blue", linewidth=1.5, label="After all cuts")
            ax.locator_params(axis="x", nbins=5)
            ax.set_xlabel(xlabel)
            ax.set_ylabel("Normalized counts")
            ax.set_title(f"True {name}")
            ax.grid(alpha=0.5)
            ax.legend()
        plt.suptitle(f"{label}: MC truth\nbefore cuts: {len(run_true_events_orig)} events, after all cuts: {len(run_true_cut)} events", fontsize=14)
        plt.tight_layout()
        save_figure(os.path.join(output_folder_base, plot_file))
        plt.close()
        print(f"Saved {plot_file}")

