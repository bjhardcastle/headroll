from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Iterable

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu

from .config import (
    CHIRP_SPECS,
    COLORS,
    DEFAULT_PLOTS_DIR,
    FIXED_SINE_SPECS,
    PLOTNAMES,
    ChirpSpec,
    FixedSineSpec,
    PlotOptions,
)
from .io import (
    condition,
    condition_count,
    count_flies,
    framerate_for_trial,
    load_mat,
    nested_freq_value,
    to_float_array,
    to_trials,
    top_level_count,
)
from .stats import circular_mean, circular_std, nanmean, nanmedian, nanstd_matlab, roundn, sem

PLOTFREQS = np.array([1, 3, 6, 10, 15, 20, 25], dtype=float)


@dataclass
class BodeStats:
    fly: str
    freqs: np.ndarray
    gainvals: list[np.ndarray]
    gainmean: np.ndarray
    gain_n: np.ndarray
    phasevals: list[np.ndarray]
    phasemean: np.ndarray
    phase_n: np.ndarray


def configure_matplotlib(options: PlotOptions) -> None:
    plt.rcParams.update(
        {
            "font.family": options.font_family,
            "font.size": options.axis_label_font_size,
            "axes.labelsize": options.axis_label_font_size,
            "axes.titlesize": options.axis_label_font_size,
            "xtick.labelsize": options.axis_label_font_size,
            "ytick.labelsize": options.axis_label_font_size,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
        }
    )


def suffix_text(suffix: str | None) -> str:
    if not suffix:
        return ""
    return suffix if suffix.startswith("_") else f"_{suffix}"


def disable_axes_child_clipping(fig: plt.Figure) -> None:
    """Match the original MATLAB plotting style: axes contents are unclipped."""
    for ax in fig.axes:
        for artist in ax.get_children():
            set_clip_on = getattr(artist, "set_clip_on", None)
            if set_clip_on is not None:
                set_clip_on(False)


def ticks_inside_limits(ticks: np.ndarray, limits: tuple[float, float]) -> np.ndarray:
    ticks = np.asarray(ticks, dtype=float)
    finite_ticks = np.unique(ticks[np.isfinite(ticks)])
    if finite_ticks.size < 2:
        return finite_ticks
    low, high = sorted(limits)
    visible_ticks = finite_ticks[(finite_ticks >= low) & (finite_ticks <= high)]
    return visible_ticks if visible_ticks.size >= 2 else finite_ticks


def first_tick_interval(ticks: np.ndarray) -> float | None:
    intervals = np.diff(np.unique(ticks))
    intervals = intervals[intervals > 0]
    if intervals.size == 0:
        return None
    return float(intervals[0])


def offset_axes(fig: plt.Figure) -> None:
    """Shorten axes to tick bounds and leave a small gap at the lower corner."""
    for ax in fig.axes:
        if ax.get_xscale() != "linear" or ax.get_yscale() != "linear":
            continue
        x_ticks = ticks_inside_limits(ax.get_xticks(), ax.get_xlim())
        y_ticks = ticks_inside_limits(ax.get_yticks(), ax.get_ylim())
        if x_ticks.size < 2 or y_ticks.size < 2:
            continue

        x_interval = first_tick_interval(x_ticks)
        y_interval = first_tick_interval(y_ticks)
        if x_interval is None or y_interval is None:
            continue

        xlim = ax.get_xlim()
        ylim = ax.get_ylim()
        ax.set_xlim(xlim[0] - x_interval / 4, xlim[1])
        ax.set_ylim(ylim[0] - y_interval / 4, ylim[1])
        ax.spines["bottom"].set_bounds(float(x_ticks[0]), float(x_ticks[-1]))
        ax.spines["left"].set_bounds(float(y_ticks[0]), float(y_ticks[-1]))


def save_figure(
    fig: plt.Figure,
    output_dir: Path,
    savename: str,
    suffix: str | None = None,
    options: PlotOptions = PlotOptions(),
    *,
    pad_unclipped_artists: bool = False,
) -> list[Path]:
    output_dir = Path(output_dir)
    name = f"{savename}{suffix_text(suffix)}"
    png_dir = output_dir / "png"
    pdf_dir = output_dir / "pdf"
    png_dir.mkdir(parents=True, exist_ok=True)
    pdf_dir.mkdir(parents=True, exist_ok=True)
    fig.patch.set_facecolor("white")
    fig.tight_layout()
    offset_axes(fig)
    disable_axes_child_clipping(fig)

    png_path = png_dir / f"{name}.png"
    pdf_path = pdf_dir / f"{name}.pdf"
    savefig_kwargs = {}
    if pad_unclipped_artists:
        savefig_kwargs = {"bbox_inches": "tight", "pad_inches": 0.05}
    fig.savefig(png_path, dpi=400, facecolor="white", **savefig_kwargs)
    fig.savefig(pdf_path, transparent=options.transparent_pdf_background, **savefig_kwargs)
    plt.close(fig)
    return [png_path, pdf_path]


def shaded_error(
    ax: plt.Axes,
    x: np.ndarray,
    y: np.ndarray,
    err: np.ndarray,
    color: tuple[float, float, float],
    linewidth: float,
    label: str | None = None,
) -> plt.Line2D:
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    err = np.asarray(err, dtype=float)
    ax.fill_between(x, y - err, y + err, color=color, alpha=0.18, linewidth=0)
    (line,) = ax.plot(x, y, color=color, linewidth=linewidth, label=label)
    return line


def interp_nan(x_old: np.ndarray, y_old: np.ndarray, x_new: np.ndarray) -> np.ndarray:
    y_old = np.asarray(y_old, dtype=float)
    valid = np.isfinite(y_old)
    if valid.sum() < 2:
        return np.full_like(x_new, np.nan, dtype=float)
    return np.interp(x_new, x_old[valid], y_old[valid])


def plot_chirp_timeseries(
    spec: ChirpSpec,
    output_dir: Path = DEFAULT_PLOTS_DIR,
    options: PlotOptions = PlotOptions(),
) -> list[Path]:
    data = load_mat(spec.mat_file)
    cond = condition(data, spec.condition)
    mean = to_float_array(cond["mean"]).ravel()
    refstim = to_float_array(data["refstim"]).ravel()
    flymeans = to_float_array(cond.get("flymeans"))
    if flymeans.ndim == 1 and flymeans.size == mean.size:
        flymeans = flymeans.reshape(1, -1)
    elif flymeans.size == 0:
        flymeans = np.empty((0, mean.size))

    fig, ax = plt.subplots(figsize=(5.0, 1.5))
    t_ref = np.linspace(10 / refstim.size, 10, refstim.size)
    ax.plot(t_ref, refstim, color=COLORS["mid_grey"], linewidth=options.default_line_width)

    t = np.linspace(10 / mean.size, 10, mean.size)
    if options.chirp_errorbar:
        err = np.zeros_like(mean)
        if flymeans.size:
            err = sem(flymeans, axis=0)
        shaded_error(ax, t, mean, err, spec.color, options.default_line_width)
    else:
        ax.plot(t, mean, color=spec.color, linewidth=options.default_line_width)

    ax.set_ylim(-32, 40)
    ax.set_yticks([-30, 0, 30])
    ax.set_yticklabels(["-30", "", "30"])
    ax.set_xlabel("Time (s)")
    ax.set_ylabel("Roll angle (deg)")
    ax.set_xlim(0, 10)
    ax.tick_params(direction="in", length=2)

    n = count_flies(cond.get("flies"))
    suffix = f"_N={n}" if n else ""
    if options.chirp_errorbar:
        suffix = f"{suffix}_mseb" if suffix else "mseb"
    return save_figure(
        fig,
        output_dir,
        f"{PLOTNAMES['chirpTimeseries']}_{spec.fly}",
        suffix,
        options,
    )


def plot_all_chirp(
    output_dir: Path = DEFAULT_PLOTS_DIR,
    options: PlotOptions = PlotOptions(),
) -> list[Path]:
    paths: list[Path] = []
    for spec in CHIRP_SPECS:
        paths.extend(plot_chirp_timeseries(spec, output_dir, options))
    return paths


def freq_indices_for_plotfreqs(stimfreqs: np.ndarray, round_power: int) -> list[int]:
    rounded = roundn(np.asarray(stimfreqs, dtype=float), round_power)
    indices: list[int] = []
    for freq in PLOTFREQS:
        matches = np.flatnonzero(np.isclose(rounded, freq, equal_nan=False))
        if matches.size:
            indices.append(int(matches[0]) + 1)
    return indices


def plot_cycles_for_spec(
    spec: FixedSineSpec,
    output_dir: Path = DEFAULT_PLOTS_DIR,
    options: PlotOptions = PlotOptions(),
) -> list[Path]:
    if not spec.cycle_conditions:
        return []
    data = load_mat(spec.fixed_file)
    stimfreqs = to_float_array(data["stimfreqs"]).ravel()
    freq_indices = freq_indices_for_plotfreqs(stimfreqs, spec.roundn_for_cycles)
    paths: list[Path] = []

    for condition_index in spec.cycle_conditions:
        fig, axes = plt.subplots(
            1,
            len(freq_indices),
            figsize=(18 / 2.54, 5.5 / 2.54),
            squeeze=False,
        )
        axes_flat = axes.ravel()
        nflies = top_level_count(data, "respcycles")

        for axis_index, freq_index in enumerate(freq_indices):
            ax = axes_flat[axis_index]
            freq = float(stimfreqs[freq_index - 1])
            all_resp: list[np.ndarray] = []
            all_stim: list[np.ndarray] = []
            fly_mean_cycles: list[np.ndarray] = []
            x_new = np.linspace(0, 1 / freq, 100)

            for fly_index in range(1, nflies + 1):
                resp_key = "relrespcycles" if options.cycle_relative_response else "respcycles"
                resp = to_trials(
                    nested_freq_value(data, resp_key, fly_index, condition_index, freq_index)
                )
                stim = to_trials(
                    nested_freq_value(data, "stimcycles", fly_index, condition_index, freq_index)
                )
                if resp.size == 0 or stim.size == 0:
                    continue
                trial_count = min(resp.shape[1], stim.shape[1])
                fly_resp: list[np.ndarray] = []
                for trial_index in range(trial_count):
                    resp_cycle = resp[:, trial_index]
                    stim_cycle = stim[:, trial_index]
                    if resp_cycle.size < 2 or stim_cycle.size < 2:
                        continue
                    fit_resp = interp_nan(
                        np.linspace(0, 1 / freq, resp_cycle.size), resp_cycle, x_new
                    )
                    fit_resp = fit_resp - nanmean(fit_resp)
                    fit_stim = interp_nan(
                        np.linspace(0, 1 / freq, stim_cycle.size), stim_cycle, x_new
                    )
                    fit_stim = fit_stim - nanmean(fit_stim)
                    if np.isfinite(fit_resp).any() and not np.allclose(
                        np.nan_to_num(fit_resp), 0
                    ):
                        all_resp.append(fit_resp)
                        fly_resp.append(fit_resp)
                    if np.isfinite(fit_stim).any() and not np.allclose(
                        np.nan_to_num(fit_stim), 0
                    ):
                        all_stim.append(fit_stim)
                if fly_resp:
                    fly_mean_cycles.append(nanmean(np.vstack(fly_resp), axis=0))

            color = spec.colors[condition_index]
            stimcycleideal = 30 * np.sin(np.linspace(0, 2 * np.pi, 100))
            if all_resp:
                indiv_data = np.vstack(fly_mean_cycles if options.cycle_individual_fly_data else all_resp).T
                mean_data = nanmean(indiv_data, axis=1)
                std_data = nanstd_matlab(indiv_data, axis=1)
                if options.cycle_shaded_error:
                    shaded_error(
                        ax,
                        np.arange(mean_data.size),
                        mean_data,
                        std_data,
                        color,
                        options.default_line_width,
                    )
                else:
                    ax.plot(indiv_data, color=(*color, 0.05), linewidth=0.1)
                    if options.cycle_individual_fly_data:
                        ax.plot(mean_data, color=color, linewidth=options.default_line_width)
            ax.plot(stimcycleideal, color=COLORS["mid_grey"], linewidth=options.default_line_width)
            ax.set_title(f"{roundn(freq, spec.roundn_for_cycles):g} Hz", loc="right")
            ax.set_ylim(-65, 65)
            ax.set_xticks([0, 99])
            ax.set_xticklabels([])
            ax.tick_params(direction="in", length=2)
            if axis_index == 0:
                ax.set_ylabel("Roll angle (deg)")
                ax.set_yticks([-30, 0, 30])
                ax.set_yticklabels(["-30", "", "30"])
            else:
                ax.set_yticks([])
                ax.spines["left"].set_visible(False)

        suffix = f"C{condition_index}_N={nflies}"
        if options.cycle_shaded_error:
            suffix += "_mseb"
        paths.extend(
            save_figure(
                fig,
                output_dir,
                f"{PLOTNAMES['CFScycles']}_{spec.fly}",
                suffix,
                options,
            )
        )
    return paths


def plot_all_cycles(
    output_dir: Path = DEFAULT_PLOTS_DIR,
    options: PlotOptions = PlotOptions(),
) -> list[Path]:
    paths: list[Path] = []
    for spec in FIXED_SINE_SPECS:
        paths.extend(plot_cycles_for_spec(spec, output_dir, options))
    return paths


def gaussian_filtering(signal: np.ndarray, sigma: float) -> np.ndarray:
    signal = np.asarray(signal, dtype=float).ravel()
    if not np.isfinite(sigma) or sigma <= 0 or signal.size == 0:
        return signal
    width = int(np.ceil(3 * sigma))
    if width < 1:
        return signal
    if signal.size < (2 * width + 1):
        return np.array([], dtype=float)
    x = np.arange(-width, width + 1)
    kernel = np.exp(-(x * x) / (2 * sigma * sigma))
    return np.convolve(signal, kernel, mode="valid") / kernel.sum()


def histogram_probability(values: np.ndarray, bins: np.ndarray) -> np.ndarray:
    finite = np.asarray(values, dtype=float)
    finite = finite[np.isfinite(finite)]
    if finite.size == 0:
        return np.full(bins.size - 1, np.nan)
    counts, _ = np.histogram(finite, bins=bins)
    total = counts.sum()
    if total == 0:
        return np.full(bins.size - 1, np.nan)
    return counts / total


def compute_slipspeed(spec: FixedSineSpec, options: PlotOptions = PlotOptions()) -> dict[str, np.ndarray]:
    data = load_mat(spec.fixed_file)
    stimfreqs = to_float_array(data["stimfreqs"]).ravel()
    rounded = np.round(stimfreqs, 1)
    freq_indices = []
    for freq in PLOTFREQS:
        matches = np.flatnonzero(np.isclose(rounded, freq, equal_nan=False))
        freq_indices.append(int(matches[0]) + 1 if matches.size else None)

    nflies = top_level_count(data, "headroll")
    max_conditions = max(
        (condition_count(data, "headroll", fly_index) for fly_index in range(1, nflies + 1)),
        default=1,
    )
    num_bins = 49
    shape = (nflies, max_conditions, PLOTFREQS.size, num_bins)
    result = {
        "x_resp": np.full(shape, np.nan),
        "n_resp": np.full(shape, np.nan),
        "x_stim": np.full(shape, np.nan),
        "n_stim": np.full(shape, np.nan),
        "median_resp": np.full(shape[:3], np.nan),
        "mode_resp": np.full(shape[:3], np.nan),
        "median_stim": np.full(shape[:3], np.nan),
        "mode_stim": np.full(shape[:3], np.nan),
    }

    for fly_index in range(1, nflies + 1):
        for condition_index in range(1, max_conditions + 1):
            for plot_freq_index, freq in enumerate(PLOTFREQS):
                freq_index = freq_indices[plot_freq_index]
                bins = np.linspace(
                    0,
                    options.plotted_as_fraction_of_max_stim * 2 * np.pi * freq * 30,
                    num_bins + 1,
                )
                centers = (bins[:-1] + bins[1:]) / 2
                result["x_resp"][fly_index - 1, condition_index - 1, plot_freq_index] = centers
                result["x_stim"][fly_index - 1, condition_index - 1, plot_freq_index] = centers
                if freq_index is None:
                    continue

                resp_trials = to_trials(
                    nested_freq_value(data, "headroll", fly_index, condition_index, freq_index)
                )
                stim_trials = to_trials(
                    nested_freq_value(data, "stims", fly_index, condition_index, freq_index)
                )
                if resp_trials.size == 0 or stim_trials.size == 0:
                    continue

                trial_count = min(resp_trials.shape[1], stim_trials.shape[1])
                resp_trial_counts = []
                stim_trial_counts = []
                resp_pool = []
                stim_pool = []
                for trial_index in range(trial_count):
                    resp = resp_trials[:, trial_index]
                    stim = stim_trials[:, trial_index]
                    if not np.isfinite(resp).any() or not np.isfinite(stim).any():
                        continue
                    sample_rate = framerate_for_trial(
                        nested_freq_value(
                            data, "framerates", fly_index, condition_index, freq_index
                        ),
                        trial_index,
                    )
                    if not np.isfinite(sample_rate) or sample_rate <= 0:
                        continue
                    sigma = sample_rate / freq / 25
                    resp = gaussian_filtering(resp, sigma)
                    stim = gaussian_filtering(stim, sigma)
                    if resp.size == 0 or stim.size == 0:
                        continue
                    size = min(resp.size, stim.size)
                    resp = resp[:size]
                    stim = stim[:size]
                    resp_vel = np.abs(np.convolve(resp, [1, -1], mode="full")[1:] * sample_rate)
                    stim_vel = np.abs(np.convolve(stim, [1, -1], mode="full")[1:] * sample_rate)
                    max_vel = options.plotted_as_fraction_of_max_stim * 2 * np.pi * freq * 30
                    bad = (stim_vel > max_vel) | (resp_vel > max_vel)
                    resp_vel = resp_vel.astype(float)
                    stim_vel = stim_vel.astype(float)
                    resp_vel[bad] = np.nan
                    stim_vel[bad] = np.nan
                    resp_pool.append(resp_vel)
                    stim_pool.append(stim_vel)
                    resp_trial_counts.append(histogram_probability(resp_vel, bins))
                    stim_trial_counts.append(histogram_probability(stim_vel, bins))

                if not resp_trial_counts:
                    continue
                resp_counts = np.vstack(resp_trial_counts)
                stim_counts = np.vstack(stim_trial_counts)
                result["n_resp"][fly_index - 1, condition_index - 1, plot_freq_index] = nanmean(
                    resp_counts, axis=0
                )
                result["n_stim"][fly_index - 1, condition_index - 1, plot_freq_index] = nanmean(
                    stim_counts, axis=0
                )

                resp_pool_arr = np.concatenate(resp_pool) if resp_pool else np.array([])
                stim_pool_arr = np.concatenate(stim_pool) if stim_pool else np.array([])
                result["median_resp"][fly_index - 1, condition_index - 1, plot_freq_index] = nanmedian(
                    resp_pool_arr
                )
                result["median_stim"][fly_index - 1, condition_index - 1, plot_freq_index] = nanmedian(
                    stim_pool_arr
                )
                resp_dist = result["n_resp"][fly_index - 1, condition_index - 1, plot_freq_index]
                stim_dist = result["n_stim"][fly_index - 1, condition_index - 1, plot_freq_index]
                if np.isfinite(resp_dist).any():
                    max_value = np.nanmax(resp_dist)
                    mode_index = np.flatnonzero(resp_dist >= 0.99 * max_value)[-1]
                    result["mode_resp"][fly_index - 1, condition_index - 1, plot_freq_index] = centers[
                        mode_index
                    ]
                if np.isfinite(stim_dist).any():
                    mode_index = int(np.nanargmax(stim_dist))
                    result["mode_stim"][fly_index - 1, condition_index - 1, plot_freq_index] = centers[
                        mode_index
                    ]
    return result


def plot_slipspeed_for_spec(
    spec: FixedSineSpec,
    output_dir: Path = DEFAULT_PLOTS_DIR,
    options: PlotOptions = PlotOptions(),
) -> list[Path]:
    result = compute_slipspeed(spec, options)
    paths: list[Path] = []
    c1, c2 = spec.slipspeed_conditions
    c1 -= 1
    c2 -= 1

    fig, axes = plt.subplots(1, PLOTFREQS.size, figsize=(18 / 2.54, 4.2 / 2.54), squeeze=False)
    n_values = []
    for fidx, freq in enumerate(PLOTFREQS):
        ax = axes.ravel()[fidx]
        hist_resp_1 = result["n_resp"][:, c1, fidx, :]
        hist_resp_2 = result["n_resp"][:, c2, fidx, :]
        valid_counts = [
            int(np.nanmax(np.sum(np.isfinite(hist_resp_1), axis=0))),
            int(np.nanmax(np.sum(np.isfinite(hist_resp_2), axis=0))),
        ]
        n = max(valid_counts)
        n_values.append(n)

        bins = np.linspace(
            0,
            options.plotted_as_fraction_of_max_stim * 2 * np.pi * freq * 30,
            50,
        )
        centers = (bins[:-1] + bins[1:]) / 2
        y2 = nanmean(hist_resp_2, axis=0)
        e2 = sem(hist_resp_2, axis=0)
        y1 = nanmean(hist_resp_1, axis=0)
        e1 = sem(hist_resp_1, axis=0)
        shaded_error(ax, centers, y2, e2, spec.colors[spec.slipspeed_conditions[1]], options.thick_line_width)
        shaded_error(ax, centers, y1, e1, spec.colors[spec.slipspeed_conditions[0]], options.thick_line_width)

        peak = np.nanmax(np.r_[y1, y2]) if np.isfinite(np.r_[y1, y2]).any() else 1
        ax.axvline(2 * np.pi * freq * 30, color="black", linestyle=":", linewidth=options.default_line_width)
        ax.set_ylim(0, 1.2 * peak)
        ax.set_xlim(0, options.plotted_as_fraction_of_max_stim * 2 * np.pi * freq * 30)
        ax.set_title(f"{freq:g} Hz", loc="right")
        if fidx == PLOTFREQS.size // 2:
            ax.set_xlabel("Retinal slipspeed (deg/s)")
        if fidx == 0:
            ax.set_ylabel("Probability")
        else:
            ax.set_yticks([])
            ax.spines["left"].set_visible(False)
        tick = round(2 * np.pi * freq * 30, -2 if freq >= 1 else 0)
        ax.set_xticks([tick])
        ax.tick_params(direction="in", length=2)

    n_min = int(np.nanmin(n_values))
    n_max = int(np.nanmax(n_values))
    suffix = f"N={n_min}" if n_min == n_max else f"N={n_min}to{n_max}"
    paths.extend(save_figure(fig, output_dir, f"{PLOTNAMES['slipspeedPDF']}_{spec.fly}", suffix, options))

    metric = "mode" if options.modeplot else "median"
    plotname = PLOTNAMES["slipspeedMode" if options.modeplot else "slipspeedMedian"]
    mean_1 = nanmean(result[f"{metric}_resp"][:, c1, :], axis=0)
    mean_2 = nanmean(result[f"{metric}_resp"][:, c2, :], axis=0)
    std_1 = nanstd_matlab(result[f"{metric}_resp"][:, c1, :], axis=0)
    std_2 = nanstd_matlab(result[f"{metric}_resp"][:, c2, :], axis=0)
    n_array = np.sum(np.isfinite(result["median_resp"][:, c1, :]), axis=0)
    mean_stim = 2 * np.pi * PLOTFREQS * 30

    fig, ax = plt.subplots(figsize=(6 / 2.54, 4 / 2.54))
    ax.plot(np.r_[0, PLOTFREQS], np.r_[0, mean_stim], color="black", linestyle=":", linewidth=options.default_line_width)
    err_2 = np.divide(std_2, np.sqrt(n_array), out=np.zeros_like(std_2), where=n_array > 0)
    err_1 = np.divide(std_1, np.sqrt(n_array), out=np.zeros_like(std_1), where=n_array > 0)
    if options.shaded_error:
        shaded_error(ax, PLOTFREQS, mean_2, err_2, spec.colors[spec.slipspeed_conditions[1]], options.thick_line_width)
        shaded_error(ax, PLOTFREQS, mean_1, err_1, spec.colors[spec.slipspeed_conditions[0]], options.thick_line_width)
        if options.errorbar_dots:
            ax.scatter(PLOTFREQS, mean_2, s=options.default_marker_size, color=spec.colors[spec.slipspeed_conditions[1]], zorder=3)
            ax.scatter(PLOTFREQS, mean_1, s=options.default_marker_size, color=spec.colors[spec.slipspeed_conditions[0]], zorder=3)
    else:
        ax.errorbar(PLOTFREQS, mean_2, yerr=err_2, color=spec.colors[spec.slipspeed_conditions[1]], capsize=0)
        ax.errorbar(PLOTFREQS, mean_1, yerr=err_1, color=spec.colors[spec.slipspeed_conditions[0]], capsize=0)

    ax.set_ylabel(f"{metric.title()} slipspeed (deg/s)")
    ax.set_xlabel("Frequency (Hz)")
    ax.set_ylim(0, 5500)
    ax.set_xlim(0, 26)
    ax.set_xticks([0, 5, 10, 15, 20, 25])
    ax.set_xticklabels(["0", "", "", "", "", "25"])
    ax.set_yticks([0, 1000, 2000, 3000, 4000, 5000])
    ax.set_yticklabels(["0", "", "", "", "", "5000"])
    ax.tick_params(direction="in", length=2)
    finite_n = n_array[np.isfinite(n_array)]
    n_min = int(np.nanmin(finite_n)) if finite_n.size else 0
    n_max = int(np.nanmax(finite_n)) if finite_n.size else 0
    suffix = f"_N={n_min}" if n_min == n_max else f"_N={n_min}to{n_max}"
    if options.shaded_error:
        suffix += "_mseb"
    paths.extend(save_figure(fig, output_dir, f"{plotname}_{spec.fly}", suffix, options))
    return paths


def plot_all_slipspeed(
    output_dir: Path = DEFAULT_PLOTS_DIR,
    options: PlotOptions = PlotOptions(),
) -> list[Path]:
    paths: list[Path] = []
    for spec in FIXED_SINE_SPECS:
        paths.extend(plot_slipspeed_for_spec(spec, output_dir, options))
    return paths


def condition_matrix(array: np.ndarray, condition_index: int, n_freqs: int) -> np.ndarray:
    arr = np.squeeze(np.asarray(array, dtype=float))
    if arr.ndim == 4:
        selected = np.squeeze(arr[..., condition_index - 1])
    elif arr.ndim == 3:
        selected = arr[:, :, condition_index - 1]
    elif arr.ndim == 2:
        if arr.shape[0] == n_freqs and arr.shape[1] >= condition_index:
            selected = arr[:, condition_index - 1][np.newaxis, :]
        elif arr.shape[1] == n_freqs:
            selected = arr
        else:
            selected = arr[:, condition_index - 1][np.newaxis, :]
    elif arr.ndim == 1:
        selected = arr[np.newaxis, :]
    else:
        raise ValueError(f"Unsupported gain/phase array shape: {arr.shape}")
    selected = np.squeeze(selected)
    if selected.ndim == 1:
        selected = selected[np.newaxis, :]
    return selected


def compute_bode_stats(spec: FixedSineSpec, options: PlotOptions = PlotOptions()) -> BodeStats:
    data = load_mat(spec.gain_file)
    stimfreqs = to_float_array(data["stimfreqs"]).ravel().astype(float)
    if spec.fly == "ea" and stimfreqs.size:
        stimfreqs = stimfreqs.copy()
        stimfreqs[0] = np.nan
    freqs = roundn(stimfreqs, -2)
    n_freqs = freqs.size
    gainvals: list[np.ndarray] = []
    phasevals: list[np.ndarray] = []
    gainmean = []
    phasemean = []
    gain_n = []
    phase_n = []

    for condition_index in spec.bode_conditions:
        gain = condition_matrix(data["resp_gain_mean"], condition_index, n_freqs)
        phase = condition_matrix(data["resp_phase_mean"], condition_index, n_freqs)
        phase = phase.copy()
        phase[~np.isfinite(gain)] = np.nan

        gain_count = np.sum(np.isfinite(gain), axis=0)
        phase_count = np.sum(np.isfinite(phase), axis=0)
        gainvals.append(gain)
        phasevals.append(phase)
        gainmean.append(nanmean(gain, axis=0))
        phasemean.append(np.degrees(circular_mean(np.radians(phase), axis=0)))
        gain_n.append(gain_count)
        phase_n.append(phase_count)

    return BodeStats(
        fly=spec.fly,
        freqs=freqs,
        gainvals=gainvals,
        gainmean=np.vstack(gainmean),
        gain_n=np.vstack(gain_n),
        phasevals=phasevals,
        phasemean=np.vstack(phasemean),
        phase_n=np.vstack(phase_n),
    )


def plot_bode_for_spec(
    spec: FixedSineSpec,
    output_dir: Path = DEFAULT_PLOTS_DIR,
    options: PlotOptions = PlotOptions(),
) -> tuple[list[Path], BodeStats]:
    stats = compute_bode_stats(spec, options)
    paths: list[Path] = []
    freqs = stats.freqs
    xticks = [0.1, 3, 6, 10, 15, 20, 25]

    fig, ax = plt.subplots(figsize=(7 / 2.54, 5 / 2.54))
    plotted_n = None
    for display_index in reversed(range(len(spec.bode_conditions))):
        condition_index = spec.bode_conditions[display_index]
        gain = stats.gainvals[display_index]
        y = stats.gainmean[display_index]
        n = stats.gain_n[display_index]
        err = np.divide(
            nanstd_matlab(gain, axis=0),
            np.sqrt(n),
            out=np.full_like(y, np.nan),
            where=n > 0,
        )
        color = spec.colors[condition_index]
        if options.bode_shaded_error:
            shaded_error(ax, freqs, y, err, color, options.thick_line_width)
            if options.errorbar_dots:
                ax.scatter(freqs, y, s=options.default_marker_size, color=color, zorder=3)
        else:
            ax.errorbar(freqs, y, yerr=err, color=color, capsize=0)
        plotted_n = n

    ax.set_ylabel("Gain (a.u.)")
    ax.set_xlim(-0.5, 25.5)
    ax.set_ylim(-0.1, 1.0)
    ax.set_yticks([0, 0.5, 1.0])
    ax.set_xticks(xticks)
    ax.set_xticklabels([])
    ax.tick_params(direction="in", length=2)
    suffix = bode_suffix(plotted_n, options.bode_shaded_error)
    paths.extend(
        save_figure(
            fig,
            output_dir,
            f"{PLOTNAMES['bode']}_{spec.fly}_gain",
            suffix,
            options,
            pad_unclipped_artists=True,
        )
    )

    fig, ax = plt.subplots(figsize=(7 / 2.54, 5 / 2.54))
    plotted_n = None
    for display_index in reversed(range(len(spec.bode_conditions))):
        condition_index = spec.bode_conditions[display_index]
        phase = stats.phasevals[display_index]
        y = stats.phasemean[display_index]
        n = stats.phase_n[display_index]
        err = np.divide(
            np.degrees(circular_std(np.radians(phase), axis=0)),
            np.sqrt(n),
            out=np.full_like(y, np.nan),
            where=n > 0,
        )
        color = spec.colors[condition_index]
        if options.bode_shaded_error:
            shaded_error(ax, freqs, y, err, color, options.thick_line_width)
            if options.errorbar_dots:
                ax.scatter(freqs, y, s=options.default_marker_size, color=color, zorder=3)
        else:
            ax.errorbar(freqs, y, yerr=err, color=color, capsize=0)
        plotted_n = n

    ax.set_ylabel("Phase (deg)")
    ax.set_xlabel("Frequency (Hz)")
    ax.set_xlim(-0.5, 25.5)
    ax.set_ylim(-204, 60)
    ax.set_yticks([-180, -120, -60, 0, 60])
    ax.set_xticks(xticks)
    ax.tick_params(direction="in", length=2)
    suffix = bode_suffix(plotted_n, options.bode_shaded_error)
    paths.extend(save_figure(fig, output_dir, f"{PLOTNAMES['bode']}_{spec.fly}_phase", suffix, options))
    return paths, stats


def bode_suffix(n_array: np.ndarray | None, shaded: bool) -> str:
    if n_array is None:
        suffix = "N=0"
    else:
        finite = n_array[np.isfinite(n_array)]
        if finite.size == 0:
            suffix = "N=0"
        elif np.nanmax(finite) == np.nanmin(finite):
            suffix = f"N={int(np.nanmax(finite))}"
        else:
            suffix = f"N={int(np.nanmin(finite))}to{int(np.nanmax(finite))}"
    if shaded:
        suffix += "_mseb"
    return suffix


def plot_all_bode(
    output_dir: Path = DEFAULT_PLOTS_DIR,
    options: PlotOptions = PlotOptions(),
) -> tuple[list[Path], dict[str, BodeStats]]:
    paths: list[Path] = []
    all_stats: dict[str, BodeStats] = {}
    for spec in FIXED_SINE_SPECS:
        spec_paths, stats = plot_bode_for_spec(spec, output_dir, options)
        paths.extend(spec_paths)
        all_stats[spec.fly] = stats
    return paths, all_stats


def rank_sum_greater(c1: np.ndarray, c2: np.ndarray) -> float:
    c1 = np.asarray(c1, dtype=float)
    c2 = np.asarray(c2, dtype=float)
    c1 = c1[np.isfinite(c1)]
    c2 = c2[np.isfinite(c2)]
    if c1.size == 0 or c2.size == 0:
        return float("nan")
    return float(mannwhitneyu(c1, c2, alternative="greater", method="asymptotic").pvalue)


def write_bode_stats(
    all_stats: dict[str, BodeStats] | None = None,
    output_dir: Path = DEFAULT_PLOTS_DIR,
    options: PlotOptions = PlotOptions(),
) -> list[Path]:
    if all_stats is None:
        all_stats = {spec.fly: compute_bode_stats(spec, options) for spec in FIXED_SINE_SPECS}
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    gain_rows: list[dict[str, object]] = []
    phase_rows: list[dict[str, object]] = []
    alpha = 0.05

    for fly in ("cv", "tb", "ea"):
        stats = all_stats[fly]
        freq = stats.freqs
        valid_freqs = np.isfinite(freq)
        alpha_corr = alpha / max(int(valid_freqs.sum()), 1)
        for idx, freq_value in enumerate(freq):
            gain_p = rank_sum_greater(stats.gainvals[0][:, idx], stats.gainvals[1][:, idx])
            phase_p = rank_sum_greater(stats.phasevals[0][:, idx], stats.phasevals[1][:, idx])
            gain_rows.append(
                {
                    "fly": fly,
                    "freq": freq_value,
                    "pval": gain_p,
                    "sig95": bool(gain_p < alpha) if np.isfinite(gain_p) else False,
                    "sig_corr": bool(gain_p < alpha_corr) if np.isfinite(gain_p) else False,
                    "intact": stats.gainmean[0, idx],
                    "haltereless": stats.gainmean[1, idx],
                    "N1": stats.gain_n[0, idx],
                    "N2": stats.gain_n[1, idx],
                    "deg1": 30 - stats.gainmean[0, idx] * 30,
                    "deg2": 30 - stats.gainmean[1, idx] * 30,
                }
            )
            phase_rows.append(
                {
                    "fly": fly,
                    "freq": freq_value,
                    "pval": phase_p,
                    "sig95": bool(phase_p < alpha) if np.isfinite(phase_p) else False,
                    "sig_corr": bool(phase_p < alpha_corr) if np.isfinite(phase_p) else False,
                    "intact": stats.phasemean[0, idx],
                    "haltereless": stats.phasemean[1, idx],
                    "N1": stats.phase_n[0, idx],
                    "N2": stats.phase_n[1, idx],
                }
            )

    gain_df = pd.DataFrame(gain_rows)
    phase_df = pd.DataFrame(phase_rows)
    gain_csv = output_dir / "bode_gain_stats.csv"
    phase_csv = output_dir / "bode_phase_stats.csv"
    workbook = output_dir / "bode_stats.xlsx"
    gain_df.to_csv(gain_csv, index=False)
    phase_df.to_csv(phase_csv, index=False)
    with pd.ExcelWriter(workbook) as writer:
        gain_df.to_excel(writer, sheet_name="gain", index=False)
        phase_df.to_excel(writer, sheet_name="phase", index=False)
    return [gain_csv, phase_csv, workbook]


def run_all_plots(
    output_dir: Path = DEFAULT_PLOTS_DIR,
    options: PlotOptions = PlotOptions(),
    include_stats: bool = True,
) -> list[Path]:
    configure_matplotlib(options)
    paths: list[Path] = []
    paths.extend(plot_all_chirp(output_dir, options))
    paths.extend(plot_all_cycles(output_dir, options))
    paths.extend(plot_all_slipspeed(output_dir, options))
    bode_paths, all_stats = plot_all_bode(output_dir, options)
    paths.extend(bode_paths)
    if include_stats:
        paths.extend(write_bode_stats(all_stats, output_dir, options))
    return paths


def run_selected_plots(
    selected: Iterable[str],
    output_dir: Path = DEFAULT_PLOTS_DIR,
    options: PlotOptions = PlotOptions(),
    include_stats: bool = True,
) -> list[Path]:
    configure_matplotlib(options)
    selected_set = set(selected)
    paths: list[Path] = []
    all_stats = None
    if "all" in selected_set:
        return run_all_plots(output_dir, options, include_stats)
    if "chirp" in selected_set:
        paths.extend(plot_all_chirp(output_dir, options))
    if "cycles" in selected_set:
        paths.extend(plot_all_cycles(output_dir, options))
    if "slipspeed" in selected_set:
        paths.extend(plot_all_slipspeed(output_dir, options))
    if "bode" in selected_set:
        bode_paths, all_stats = plot_all_bode(output_dir, options)
        paths.extend(bode_paths)
    if "stats" in selected_set or (include_stats and "bode" in selected_set):
        paths.extend(write_bode_stats(all_stats, output_dir, options))
    return paths
