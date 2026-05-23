from __future__ import annotations

import numpy as np
import matplotlib.pyplot as plt
from PIL import Image

from headroll.config import CHIRP_SPECS, FIXED_SINE_SPECS, PlotOptions
from headroll.io import condition, load_mat
from headroll.plots import (
    compute_bode_stats,
    compute_slipspeed,
    configure_matplotlib,
    plot_bode_for_spec,
    plot_cycles_for_spec,
    plot_chirp_timeseries,
    save_figure,
)
from headroll.stats import calc_gain_phase, circular_mean


def test_chirp_loader_reads_processed_mat_file() -> None:
    spec = CHIRP_SPECS[0]
    data = load_mat(spec.mat_file)
    cond = condition(data, spec.condition)
    assert cond["mean"].shape == data["refstim"].shape
    assert cond["mean"].size == 8000


def test_bode_stats_preserve_frequency_axis() -> None:
    spec = next(spec for spec in FIXED_SINE_SPECS if spec.fly == "cv")
    stats = compute_bode_stats(spec)
    assert stats.gainmean.shape == (2, stats.freqs.size)
    assert stats.phasemean.shape == (2, stats.freqs.size)
    assert np.isfinite(stats.gainmean[:, :5]).any()


def test_slipspeed_result_has_expected_bins() -> None:
    spec = next(spec for spec in FIXED_SINE_SPECS if spec.fly == "tb")
    result = compute_slipspeed(spec)
    assert result["n_resp"].shape[-1] == 49
    assert result["mode_resp"].shape[-1] == 7
    assert np.isfinite(result["mode_resp"]).any()


def test_plot_chirp_timeseries_writes_png_and_pdf(tmp_path) -> None:
    paths = plot_chirp_timeseries(CHIRP_SPECS[0], output_dir=tmp_path, options=PlotOptions())
    assert len(paths) == 2
    assert all(path.exists() for path in paths)


def test_cycles_only_leftmost_subplot_has_y_ticks(monkeypatch, tmp_path) -> None:
    captured_figs: list[plt.Figure] = []

    def capture_figure(fig, output_dir, savename, suffix=None, options=PlotOptions()):
        captured_figs.append(fig)
        return []

    monkeypatch.setattr("headroll.plots.save_figure", capture_figure)
    spec = next(spec for spec in FIXED_SINE_SPECS if spec.fly == "cv")

    try:
        plot_cycles_for_spec(spec, output_dir=tmp_path, options=PlotOptions())
        axes = captured_figs[0].axes

        assert axes[0].get_title(loc="right") == "1 Hz"
        np.testing.assert_array_equal(axes[0].get_yticks(), [-30, 0, 30])
        for ax in axes[1:]:
            assert ax.get_yticks().size == 0
    finally:
        for fig in captured_figs:
            plt.close(fig)


def test_bode_gain_plot_canvas_includes_unclipped_trace(tmp_path) -> None:
    configure_matplotlib(PlotOptions())
    spec = next(spec for spec in FIXED_SINE_SPECS if spec.fly == "tb")

    paths, _ = plot_bode_for_spec(spec, output_dir=tmp_path, options=PlotOptions())

    gain_png = next(path for path in paths if path.suffix == ".png" and "_gain_" in path.name)
    image = Image.open(gain_png).convert("RGB")
    pixels = np.asarray(image)
    nonwhite = np.any(pixels < 245, axis=2)

    assert not nonwhite[-2:].any()


def test_configure_matplotlib_uses_arial_by_default() -> None:
    configure_matplotlib(PlotOptions())
    assert plt.rcParams["font.family"] == ["Arial"]


def test_save_figure_disables_axes_child_clipping(tmp_path) -> None:
    fig, ax = plt.subplots()
    (line,) = ax.plot([0, 1], [-1, 1])
    band = ax.fill_between([0, 1], [-1, -1], [1, 1])
    dots = ax.scatter([0, 1], [-1, 1])
    ax.set_ylim(0, 1)

    save_figure(fig, tmp_path, "unclipped")

    assert not line.get_clip_on()
    assert not band.get_clip_on()
    assert not dots.get_clip_on()


def test_save_figure_offsets_axes_from_plot_corner(tmp_path) -> None:
    fig, ax = plt.subplots()
    ax.plot([0, 4], [0, 8])
    ax.set_xlim(0, 4)
    ax.set_ylim(0, 8)
    ax.set_xticks([0, 2, 4])
    ax.set_yticks([0, 4, 8])

    save_figure(fig, tmp_path, "offset_axes")

    assert ax.get_xlim()[0] == -0.5
    assert ax.get_ylim()[0] == -1.0
    assert ax.spines["bottom"].get_bounds() == (0, 4)
    assert ax.spines["left"].get_bounds() == (0, 8)


def test_circular_mean_wraps_angles() -> None:
    angles = np.radians(np.array([179, -179]))
    assert abs(np.degrees(circular_mean(angles, axis=0))) > 170


def test_calc_gain_phase_on_sine_trace() -> None:
    sample_rate = 1000
    frequency = 5
    time = np.arange(0, 4, 1 / sample_rate)
    stim = np.sin(2 * np.pi * frequency * time)
    resp = 0.5 * stim
    rel_resp = stim - resp
    result = calc_gain_phase(
        stim=stim,
        resp=resp,
        rel_resp=rel_resp,
        resp_used=resp,
        sample_rate=sample_rate,
        stim_frequency=frequency,
    )
    assert np.isfinite(result.gain)
    assert np.isfinite(result.phase_degrees)
