import numpy as np
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import os
import sys
import argparse
import json
import csv
from scipy import stats
from scipy.special import gammaln
from scipy.ndimage import gaussian_filter
import emcee
import h5py

# import custom libs
sys.path.append("../python")
from cuts import *
from plotting import *
from libs import *
from name_index_association import *


parser = argparse.ArgumentParser(description='Process some integers.')
parser.add_argument('-j', type=str, help='the json file with the parameters')
parser.add_argument('--plot-format', type=str, choices=['png', 'pdf'], default=None, help='format of the saved plots (overrides "plot_format" in the json, default png)')
parser.add_argument('--replot', action='store_true', help='do not sample, only remake the plots from the saved chain (or saved histogram if the chain file is missing)')
parser.add_argument('--resample', action='store_true', help='discard the saved chain and sample from scratch')
args = parser.parse_args()

# Load the parameters from the json file
with open(args.j) as f:
    parameters = json.load(f)

set_plot_format(args.plot_format or parameters.get("plot_format", "png"))

output_folder_base = parameters["folders"]["output_folder_base"]
if output_folder_base[-1] == "/":
    output_folder_base = output_folder_base[:-1]

if not os.path.exists(output_folder_base):
    os.makedirs(output_folder_base)

# ------------------ Load candidate counts from a data_data_comparison.py run -----------------------
data_data_output_folder_base = parameters["folders"]["data_data_output_folder_base"]
data_data_folder = data_data_output_folder_base + "_" + parameters["analysis"]["TP_RATE"] + "_cuts_" + str(parameters["analysis"]["apply_cuts"])

events_csv_path = os.path.join(data_data_folder, "events_passing_all_cuts.csv")
with open(events_csv_path, newline='') as csvfile:
    reader = csv.DictReader(csvfile)
    is_signal_column = [row["IsSignal"] for row in reader]

N_on = is_signal_column.count("Signal")
N_off = is_signal_column.count("Background")

print(f"Read candidate counts from {events_csv_path}")
print(f"N_on (signal candidates) = {N_on}")
print(f"N_off (background candidates) = {N_off}")

# ------------------ Livetimes from the JSON config -----------------------
T_on = parameters["signal"]["run_parameters"]["spill_on"]["total_time"]
T_off = parameters["bkg"]["run_parameters"]["spill_off"]["total_time"]

print(f"T_on (hours) = {T_on}")
print(f"T_off (hours) = {T_off}")

# ------------------ Simple formula significance (Wilks, 1 dof) -----------------------
if N_off <= 0 or T_off <= 0:
    print(f"Cannot estimate expected background: N_off={N_off}, T_off={T_off}. Exiting.")
    sys.exit(1)

mu = N_off * (T_on / T_off)

if N_on > 0:
    test_statistic = max(0.0, 2 * (N_on * np.log(N_on / mu) + mu - N_on))
else:
    test_statistic = 0.0

# Wilks' theorem: this test statistic is asymptotically chi2 with 1 dof, i.e.
# the square of a standard normal. Working with sqrt(test_statistic) directly
# (instead of round-tripping through chi2.cdf/norm.ppf) avoids catastrophic
# loss of precision for large excesses, where 1 - p_value rounds to 1.0.
sign = 1.0 if N_on >= mu else -1.0
sigma_equivalent = sign * np.sqrt(test_statistic)
p_value = stats.norm.sf(sigma_equivalent)

print(f"Expected background in on-window (mu) = {mu}")
print(f"Test statistic = {test_statistic}")
print(f"P-value (one-sided, 1 dof) = {p_value}")
print(f"Significance (sigma equivalent) = {sigma_equivalent}")

# ------------------ Save results to file -----------------------
output_file = os.path.join(output_folder_base, "significance_results.txt")
with open(output_file, "w") as f:
    f.write(f"N_on (signal candidates): {N_on}\n")
    f.write(f"N_off (background candidates): {N_off}\n")
    f.write(f"T_on (hours): {T_on}\n")
    f.write(f"T_off (hours): {T_off}\n")
    f.write(f"Expected background in on-window (mu): {mu}\n")
    f.write(f"Test statistic: {test_statistic}\n")
    f.write(f"P-value (one-sided, 1 dof): {p_value}\n")
    f.write(f"Significance (sigma equivalent): {sigma_equivalent}\n")

print(f"Results saved to {output_file}")

# ------------------ MCMC sampling of the on/off Poisson likelihood -----------------------
mcmc_settings = parameters["settings"]
nwalkers = mcmc_settings["nwalkers"]
nsteps = mcmc_settings["nsteps"]
nburn = mcmc_settings["nburn"]
b_rate_limits = mcmc_settings["b_rate_limits"]
n_rate_limits = mcmc_settings["n_rate_limits"]


def loglike(theta, N_on, N_off, T_on, T_off):
    # theta: [R_SpillOFF, R_nu], both in events/hour
    R_SpillOFF, R_nu = theta
    expected_on = T_on * (R_SpillOFF + R_nu)
    expected_off = T_off * R_SpillOFF
    logl_on = N_on * np.log(expected_on + 1e-15) - expected_on - gammaln(N_on + 1)
    logl_off = N_off * np.log(expected_off + 1e-15) - expected_off - gammaln(N_off + 1)
    return logl_on + logl_off


def logprior(theta, b_rate_limits, n_rate_limits):
    R_SpillOFF, R_nu = theta
    if b_rate_limits[0] < R_SpillOFF < b_rate_limits[1] and n_rate_limits[0] < R_nu < n_rate_limits[1]:
        return 0.0
    return -np.inf


def logpost(theta, N_on, N_off, T_on, T_off, b_rate_limits, n_rate_limits):
    lp = logprior(theta, b_rate_limits, n_rate_limits)
    if not np.isfinite(lp):
        return -np.inf
    return lp + loglike(theta, N_on, N_off, T_on, T_off)


ndim = 2

# The chain is stored in an HDF5 file so the plots can be remade (--replot)
# without resampling, and so a later run with a larger "nsteps" in the json
# continues the existing chain from its last position instead of restarting.
# The 2D posterior histogram and summary numbers go to a small npz as well.
chain_file = os.path.join(output_folder_base, "mcmc_chain.h5")
hist_file = os.path.join(output_folder_base, "mcmc_posterior_hist.npz")

# inputs that define the posterior: a stored chain is only reused if they match
chain_metadata = {
    "N_on": N_on,
    "N_off": N_off,
    "T_on": T_on,
    "T_off": T_off,
    "b_rate_limits": b_rate_limits,
    "n_rate_limits": n_rate_limits,
    "nwalkers": nwalkers,
}


def append_to_chain_file(chain, log_prob):
    # chain: (steps, nwalkers, ndim), log_prob: (steps, nwalkers); datasets grow along the step axis
    with h5py.File(chain_file, "a") as f:
        if "chain" not in f:
            f.create_dataset("chain", data=chain, maxshape=(None, nwalkers, ndim), chunks=True)
            f.create_dataset("log_prob", data=log_prob, maxshape=(None, nwalkers), chunks=True)
            for key, value in chain_metadata.items():
                f.attrs[key] = value
        else:
            n_old = f["chain"].shape[0]
            f["chain"].resize(n_old + chain.shape[0], axis=0)
            f["chain"][n_old:] = chain
            f["log_prob"].resize(n_old + log_prob.shape[0], axis=0)
            f["log_prob"][n_old:] = log_prob


if args.resample and os.path.exists(chain_file):
    print(f"--resample: removing the stored chain {chain_file}")
    os.remove(chain_file)

n_stored = 0
if os.path.exists(chain_file):
    with h5py.File(chain_file, "r") as f:
        mismatched = [key for key, value in chain_metadata.items() if not np.allclose(f.attrs[key], value)]
        if mismatched:
            print(f"The stored chain {chain_file} was produced with different {mismatched} "
                  f"(stored: {[f.attrs[k] for k in mismatched]}, now: {[chain_metadata[k] for k in mismatched]}). "
                  f"Rerun with --resample to discard it.")
            sys.exit(1)
        n_stored = f["chain"].shape[0]
        last_positions = f["chain"][-1]
    print(f"Found a stored chain with {n_stored} steps in {chain_file}")

if not args.replot and n_stored < nsteps:
    if n_stored == 0:
        print(f"Sampling {nsteps} steps from scratch")
        start_positions = np.array([b_rate_limits[0], n_rate_limits[0]]) + np.random.rand(nwalkers, ndim) * np.array(
            [b_rate_limits[1] - b_rate_limits[0], n_rate_limits[1] - n_rate_limits[0]]
        )
    else:
        print(f"Continuing the stored chain by {nsteps - n_stored} steps (to reach nsteps = {nsteps})")
        start_positions = last_positions
    sampler = emcee.EnsembleSampler(
        nwalkers, ndim, logpost, args=(N_on, N_off, T_on, T_off, b_rate_limits, n_rate_limits)
    )
    sampler.run_mcmc(start_positions, nsteps - n_stored, progress=True)
    print(f"Mean acceptance fraction of the new steps: {np.mean(sampler.acceptance_fraction):.3f}")
    append_to_chain_file(sampler.get_chain(), sampler.get_log_prob())
    del sampler
elif n_stored < nsteps:
    print(f"--replot: only {n_stored} of the requested {nsteps} steps are stored, using those")
elif n_stored > nsteps:
    print(f"Using the first {nsteps} of the {n_stored} stored steps (nsteps in the json)")

if os.path.exists(chain_file):
    with h5py.File(chain_file, "r") as f:
        samples = f["chain"][:nsteps]
    n_steps_used = samples.shape[0]
    if nburn >= n_steps_used:
        print(f"nburn = {nburn} discards the whole chain ({n_steps_used} steps). Exiting.")
        sys.exit(1)
    flat_samples = samples[nburn:].reshape(-1, ndim)

    R_SpillOFF_samples = flat_samples[:, 0]
    R_nu_samples = flat_samples[:, 1]

    summary = {
        "n_steps_used": n_steps_used,
        "R_SpillOFF_median": np.median(R_SpillOFF_samples),
        "R_nu_median": np.median(R_nu_samples),
        "R_nu_std": np.std(R_nu_samples),
    }
    summary["R_nu_16"], summary["R_nu_84"] = np.percentile(R_nu_samples, [16, 84])
    summary["R_nu_2p5"], summary["R_nu_97p5"] = np.percentile(R_nu_samples, [2.5, 97.5])

    H, xedges, yedges = np.histogram2d(
        R_SpillOFF_samples, R_nu_samples, bins=(100, 100), range=[b_rate_limits, n_rate_limits]
    )
    np.savez(hist_file, H=H, xedges=xedges, yedges=yedges, nwalkers=nwalkers, nburn=nburn, **summary)
    print(f"Posterior histogram saved to {hist_file}")
    del flat_samples, R_SpillOFF_samples, R_nu_samples
elif args.replot and os.path.exists(hist_file):
    print(f"--replot: no chain file, using the stored histogram {hist_file} (walker trace plot skipped)")
    samples = None
    hist_data = np.load(hist_file)
    if hist_data["nburn"] != nburn or hist_data["nwalkers"] != nwalkers:
        print(f"Note: the stored histogram used nburn = {hist_data['nburn']}, nwalkers = {hist_data['nwalkers']}")
    H, xedges, yedges = hist_data["H"], hist_data["xedges"], hist_data["yedges"]
    summary = {key: hist_data[key].item() for key in
               ["n_steps_used", "R_SpillOFF_median", "R_nu_median", "R_nu_std",
                "R_nu_16", "R_nu_84", "R_nu_2p5", "R_nu_97p5"]}
else:
    print(f"--replot: neither {chain_file} nor {hist_file} exists, run without --replot first. Exiting.")
    sys.exit(1)

R_SpillOFF_median = summary["R_SpillOFF_median"]
R_nu_median = summary["R_nu_median"]
R_nu_std = summary["R_nu_std"]
R_nu_16, R_nu_84 = summary["R_nu_16"], summary["R_nu_84"]
R_nu_2p5, R_nu_97p5 = summary["R_nu_2p5"], summary["R_nu_97p5"]

# Approximate "sigma" from the posterior, valid when the posterior is
# roughly Gaussian; the Phase-1 Wilks-theorem sigma above is the more
# rigorous number, this is a cross-check from the full sampled posterior.
mcmc_sigma_approx = R_nu_median / R_nu_std if R_nu_std > 0 else float("nan")

print(f"MCMC: R_SpillOFF posterior median = {R_SpillOFF_median}")
print(f"MCMC: R_nu posterior median = {R_nu_median} "
      f"(68% CI: [{R_nu_16}, {R_nu_84}], 95% CI: [{R_nu_2p5}, {R_nu_97p5}])")
print(f"MCMC: significance approx (R_nu_median / R_nu_std) = {mcmc_sigma_approx}")

# ---- walker trace diagnostic plot ----
if samples is not None:
    param_labels = [r"$R_{\mathrm{SpillOFF}}$", r"$R_{\nu}$"]
    fig, axes = plt.subplots(ndim, 1, figsize=(8, 6), sharex=True)
    for i in range(ndim):
        # rasterized: millions of points would make a vector pdf unusable
        axes[i].plot(samples[:, :, i], alpha=0.3, color="k", rasterized=True)
        axes[i].set_ylabel(param_labels[i])
    axes[-1].set_xlabel("Step")
    plt.tight_layout()
    save_figure(os.path.join(output_folder_base, "mcmc_chains.png"), dpi=150)
    plt.clf()
    plt.close(fig)
    del samples

# ---- 2D posterior density with credible-region contours ----
H = H.T
# Smoothing before contouring removes the jaggedness of the finite-sample
# histogram; kept as a separate density so both the raw and smoothed contours
# can be produced and compared side by side.
H_smooth = gaussian_filter(H, sigma=1.5)

xcenters = 0.5 * (xedges[:-1] + xedges[1:])
ycenters = 0.5 * (yedges[:-1] + yedges[1:])
X, Y = np.meshgrid(xcenters, ycenters)
max_idx = np.unravel_index(np.argmax(H), H.shape)
R_SpillOFF_mode = xcenters[max_idx[1]]
R_nu_mode = ycenters[max_idx[0]]

# Credible regions: use the standard 1D-Gaussian quantiles for n = 1, 3, 5
# sigma (i.e. the probability enclosed within [-n, n] for a 1D Gaussian),
# which is the CDF of a chi2 distribution with 1 degree of freedom evaluated
# at n^2. These are the usual "n-sigma equivalent" fractions (68.27%,
# 99.73%, 99.99994%), independent of the 2D nature of this posterior; the
# plot itself reports the enclosed probability, not the radius, to keep the
# vocabulary purely Bayesian (credible regions, not sigma significances).
contour_radii = [1, 3, 5]
# Distinct colors per sigma level, aligned with contour_radii; red is reserved
# for the posterior-mode marker so it is excluded here.
contour_colors = ["white", "cyan", "magenta"]
enclosed_fractions = [stats.chi2.cdf(r ** 2, df=1) for r in contour_radii]


def plot_posterior_contours(contour_density, output_path, title_suffix=""):
    density_sorted = np.sort(contour_density.flatten())[::-1]
    density_cumsum = np.cumsum(density_sorted)
    density_cumsum /= density_cumsum[-1]

    thresholds = []
    for frac in enclosed_fractions:
        idx = np.where(density_cumsum >= frac)[0]
        thresholds.append(density_sorted[idx[0]] if len(idx) > 0 else density_sorted[-1])

    # matplotlib needs strictly increasing levels; larger sigma -> larger
    # enclosed fraction -> lower density threshold, so sort ascending and drop
    # duplicates (can happen at high sigma if the binning is too coarse).
    order = np.argsort(thresholds)
    contour_levels = []
    level_colors = []
    level_labels = []
    for i in order:
        level = thresholds[i]
        if contour_levels and level <= contour_levels[-1]:
            continue
        contour_levels.append(level)
        pct = enclosed_fractions[i] * 100
        pct_str = f"{pct:.4f}%" if pct >= 99.99 else f"{pct:.1f}%"
        level_colors.append(contour_colors[i])
        level_labels.append(f"{pct_str} CR")

    plt.figure(figsize=(7, 6))
    # same rendering as plt.hist2d of the samples, but from the stored histogram
    plt.pcolormesh(xedges, yedges, H, rasterized=True)
    plt.colorbar(label="Counts")
    if len(contour_levels) > 0:
        plt.contour(X, Y, contour_density, levels=contour_levels, colors=level_colors, linewidths=1.5)
    mode_scatter = plt.scatter(R_SpillOFF_mode, R_nu_mode, color="red", marker="x", s=80,
                                label=rf"Mode: $R_{{\mathrm{{SpillOFF}}}} = {R_SpillOFF_mode:.3f}$, "
                                      rf"$R_{{\nu}} = {R_nu_mode:.3f}$")
    plt.xlabel(r"$R_{\mathrm{SpillOFF}}$ (events / hour)")
    plt.ylabel(r"$R_{\nu}$ (events / hour)")
    plt.xlim(0, 1.5)
    plt.ylim(0, 6)
    plt.title(rf"MCMC posterior of ($R_{{\mathrm{{SpillOFF}}}}$, $R_{{\nu}}$){title_suffix}")
    ax = plt.gca()
    mode_legend = ax.legend(handles=[mode_scatter], loc="upper right")
    ax.add_artist(mode_legend)
    if len(contour_levels) > 0:
        # Innermost (smallest sigma) contour first, drawn as a separate legend
        # box anchored below the mode legend rather than labelling in place.
        contour_handles = [Line2D([0], [0], color=c, lw=1.5, label=lbl)
                            for c, lbl in reversed(list(zip(level_colors, level_labels)))]
        ax.legend(handles=contour_handles, loc="upper right", bbox_to_anchor=(1.0, 0.90))
    save_figure(output_path, dpi=200)
    plt.clf()
    plt.close()


plot_posterior_contours(
    H, os.path.join(output_folder_base, "mcmc_posterior_contours_raw.png"), title_suffix=" [raw]"
)
plot_posterior_contours(
    H_smooth, os.path.join(output_folder_base, "mcmc_posterior_contours_smoothed.png"), title_suffix=" [smoothed]"
)

# ---- save MCMC results ----
mcmc_output_file = os.path.join(output_folder_base, "mcmc_significance_results.txt")
with open(mcmc_output_file, "w") as f:
    f.write(f"nwalkers: {nwalkers}\n")
    f.write(f"nsteps: {summary['n_steps_used']}\n")
    f.write(f"nburn (discarded): {nburn}\n")
    f.write(f"R_SpillOFF prior range (events/hour): {b_rate_limits}\n")
    f.write(f"R_nu prior range (events/hour): {n_rate_limits}\n")
    f.write(f"R_SpillOFF posterior median: {R_SpillOFF_median}\n")
    f.write(f"R_SpillOFF posterior mode: {R_SpillOFF_mode}\n")
    f.write(f"R_nu posterior median: {R_nu_median}\n")
    f.write(f"R_nu posterior mode: {R_nu_mode}\n")
    f.write(f"R_nu 68% credible interval: [{R_nu_16}, {R_nu_84}]\n")
    f.write(f"R_nu 95% credible interval: [{R_nu_2p5}, {R_nu_97p5}]\n")
    f.write(f"MCMC significance approx (R_nu_median / R_nu_std): {mcmc_sigma_approx}\n")
    f.write(f"Simple-formula significance (sigma equivalent, for comparison): {sigma_equivalent}\n")

print(f"MCMC results saved to {mcmc_output_file}")
