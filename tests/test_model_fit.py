from __future__ import annotations

import csv
from dataclasses import replace

import numpy as np

from headroll.model import HeadModelParams
from headroll.model_fit import (
    ModelFitData,
    bootstrap_parameter_uncertainty,
    fit_passive_model,
    objective_for_parameters,
    passive_frequency_response,
    run_model_fit_analysis,
    sensitivity_rows,
)


def synthetic_fit_data(params: HeadModelParams, n_flies: int = 4) -> ModelFitData:
    frequencies = np.array([10.0, 15.0, 20.0, 25.0])
    gain, phase = passive_frequency_response(frequencies, params)
    fly_offsets = np.linspace(-0.03, 0.03, n_flies)[:, np.newaxis]
    return ModelFitData(
        frequencies_hz=frequencies,
        gain=gain[np.newaxis, :] * (1.0 + fly_offsets),
        phase_degrees=phase[np.newaxis, :] + 3.0 * fly_offsets,
    )


def test_objective_for_parameters_is_finite() -> None:
    params = replace(
        HeadModelParams(),
        torsional_stiffness=4e-8,
        torsional_damping=2e-9,
    )
    data = synthetic_fit_data(params)

    objective = objective_for_parameters(
        params.torsional_stiffness,
        params.torsional_damping,
        data,
    )

    assert np.isfinite(objective)


def test_fit_passive_model_recovers_synthetic_regime_and_improves_baseline() -> None:
    true_params = replace(
        HeadModelParams(),
        torsional_stiffness=4e-8,
        torsional_damping=2e-9,
    )
    data = synthetic_fit_data(true_params)

    result = fit_passive_model(data)

    assert result.objective < result.baseline_objective
    np.testing.assert_allclose(
        result.params.torsional_stiffness,
        true_params.torsional_stiffness,
        rtol=0.05,
    )
    np.testing.assert_allclose(
        result.params.torsional_damping,
        true_params.torsional_damping,
        rtol=0.05,
    )


def test_sensitivity_rows_have_expected_columns_and_finite_values() -> None:
    params = replace(
        HeadModelParams(),
        torsional_stiffness=4e-8,
        torsional_damping=2e-9,
    )
    result = fit_passive_model(synthetic_fit_data(params))

    rows = sensitivity_rows(result, factors=(0.75, 1.0, 1.25))

    assert len(rows) == 9
    expected = {
        "species",
        "condition",
        "min_frequency_hz",
        "max_frequency_hz",
        "stiffness_factor",
        "damping_factor",
        "torsional_stiffness",
        "torsional_damping",
        "objective",
        "relative_objective",
    }
    assert set(rows[0]) == expected
    assert all(np.isfinite(row["objective"]) for row in rows)


def test_bootstrap_parameter_uncertainty_is_reproducible() -> None:
    params = replace(
        HeadModelParams(),
        torsional_stiffness=4e-8,
        torsional_damping=2e-9,
    )
    data = synthetic_fit_data(params)

    first = bootstrap_parameter_uncertainty(data, n_bootstrap=8, seed=123)
    second = bootstrap_parameter_uncertainty(data, n_bootstrap=8, seed=123)

    assert first == second
    assert np.isfinite(first.stiffness_low)
    assert np.isfinite(first.damping_high)


def test_run_model_fit_analysis_writes_expected_csvs(tmp_path) -> None:
    paths = run_model_fit_analysis(output_dir=tmp_path, n_bootstrap=2)

    assert {path.name for path in paths} == {
        "model_fit_summary.csv",
        "model_sensitivity.csv",
    }
    assert all(path.exists() for path in paths)

    with (tmp_path / "model_fit_summary.csv").open(newline="", encoding="utf-8") as handle:
        row = next(csv.DictReader(handle))
    assert row["analysis"] == "passive_head_neck_plausibility_fit"
    assert float(row["torsional_stiffness"]) > 0
