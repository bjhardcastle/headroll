from __future__ import annotations

import numpy as np
import pandas as pd

from headroll.revision_analysis import (
    bootstrap_mean_diff_ci,
    conventional_complex_response,
    holm_adjusted_pvalues,
    run_revision_analysis,
    tracking_error,
)
from headroll.config import FIXED_SINE_SPECS
from headroll.io import load_mat


def test_run_revision_analysis_writes_expected_tables(tmp_path) -> None:
    paths = run_revision_analysis(tmp_path)

    names = {path.name for path in paths}
    assert names == {
        "dataset_metadata.csv",
        "fixed_sine_frequency_response.csv",
        "tracking_error.csv",
        "intact_vs_haltereless_stats.csv",
        "stimulus_fidelity.csv",
    }
    assert all(path.exists() for path in paths)

    frequency_response = pd.read_csv(tmp_path / "fixed_sine_frequency_response.csv")
    assert {
        "species",
        "condition_index",
        "condition_label",
        "fly_row_index",
        "frequency",
        "gain_magnitude",
        "phase_degrees",
        "complex_real",
        "complex_imag",
        "coordinate_frame",
    }.issubset(frequency_response.columns)

    stats = pd.read_csv(tmp_path / "intact_vs_haltereless_stats.csv")
    assert {
        "p_uncorrected",
        "p_holm",
        "effect_size",
        "ci_low",
        "ci_high",
        "n_intact",
        "n_haltereless",
        "metric",
    }.issubset(stats.columns)


def test_frequency_response_uses_nonnegative_conventional_gain(tmp_path) -> None:
    run_revision_analysis(tmp_path)
    table = pd.read_csv(tmp_path / "fixed_sine_frequency_response.csv")
    finite = table[np.isfinite(table["gain_magnitude"])]

    assert (finite["gain_magnitude"] >= 0).all()
    assert {"thorax_relative_stabilization", "head_camera_frame"}.issubset(
        set(table["coordinate_frame"])
    )
    complex_magnitude = np.hypot(finite["complex_real"], finite["complex_imag"])
    np.testing.assert_allclose(complex_magnitude, finite["gain_magnitude"], atol=1e-12)


def test_stabilization_response_matches_matlab_gain_phase_values(tmp_path) -> None:
    run_revision_analysis(tmp_path)
    table = pd.read_csv(tmp_path / "fixed_sine_frequency_response.csv")
    spec = next(spec for spec in FIXED_SINE_SPECS if spec.fly == "cv")
    mat = load_mat(spec.gain_file)
    signed_gain = mat["resp_gain_mean"][0, 0, 0]
    phase = mat["resp_phase_mean"][0, 0, 0]
    expected = conventional_complex_response(signed_gain, phase)

    row = table[
        (table["species"] == "cv")
        & (table["coordinate_frame"] == "thorax_relative_stabilization")
        & (table["condition_index"] == 1)
        & (table["fly_row_index"] == 1)
        & (table["frequency_index"] == 1)
    ].iloc[0]

    np.testing.assert_allclose(row["complex_real"], np.real(expected), atol=1e-12)
    np.testing.assert_allclose(row["complex_imag"], np.imag(expected), atol=1e-12)


def test_tracking_error_edge_cases() -> None:
    assert tracking_error(1.0, 0.0) == 0.0
    assert tracking_error(0.0, 90.0) == 1.0
    assert np.isclose(tracking_error(1.0, 180.0), 2.0)
    assert np.isnan(tracking_error(np.nan, 0.0))

    values = tracking_error(np.array([1.0, 0.0, np.nan]), np.array([0.0, 90.0, 0.0]))
    np.testing.assert_allclose(values[:2], [0.0, 1.0])
    assert np.isnan(values[2])


def test_holm_adjusted_pvalues_are_monotone_in_sorted_order() -> None:
    p_values = np.array([0.04, 0.01, np.nan, 0.03])
    adjusted = holm_adjusted_pvalues(p_values)

    finite_order = np.argsort(p_values[np.isfinite(p_values)])
    sorted_adjusted = adjusted[np.isfinite(p_values)][finite_order]
    assert np.all(np.diff(sorted_adjusted) >= 0)
    assert np.all(adjusted[np.isfinite(p_values)] >= p_values[np.isfinite(p_values)])
    assert np.isnan(adjusted[2])


def test_bootstrap_ci_is_reproducible() -> None:
    first = np.array([1.0, 2.0, 3.0])
    second = np.array([0.5, 1.5, 2.5])

    assert bootstrap_mean_diff_ci(first, second, seed=123) == bootstrap_mean_diff_ci(
        first,
        second,
        seed=123,
    )


def test_dataset_metadata_flags_e_tenax_n1(tmp_path) -> None:
    run_revision_analysis(tmp_path)
    metadata = pd.read_csv(tmp_path / "dataset_metadata.csv")
    et = metadata[(metadata["dataset_type"] == "chirp") & (metadata["species"] == "et")].iloc[0]

    assert et["fly_count"] == 1
    assert bool(et["illustrative_n1"])
