from __future__ import annotations

import csv
from dataclasses import dataclass, replace
from pathlib import Path

import numpy as np
from scipy.optimize import minimize

from .config import DEFAULT_PLOTS_DIR, MAT_DIR
from .io import load_mat
from .model import HeadModelParams


@dataclass(frozen=True)
class ModelFitData:
    frequencies_hz: np.ndarray
    gain: np.ndarray
    phase_degrees: np.ndarray
    species: str = "Eristalis aeneus"
    condition: str = "intact"
    min_frequency_hz: float = 10.0

    @property
    def n_flies(self) -> int:
        return int(self.gain.shape[0]) if self.gain.ndim == 2 else 0

    @property
    def n_observations(self) -> int:
        return int(np.sum(np.isfinite(self.gain) & np.isfinite(self.phase_degrees)))


@dataclass(frozen=True)
class BootstrapSummary:
    seed: int
    n_bootstrap: int
    stiffness_median: float
    stiffness_low: float
    stiffness_high: float
    damping_median: float
    damping_low: float
    damping_high: float


@dataclass(frozen=True)
class ModelFitResult:
    params: HeadModelParams
    objective: float
    baseline_objective: float
    data: ModelFitData
    bootstrap: BootstrapSummary | None = None


def passive_frequency_response(
    frequencies_hz: np.ndarray,
    params: HeadModelParams,
) -> tuple[np.ndarray, np.ndarray]:
    """Return conventional nonnegative gain magnitude and phase for the passive ODE."""
    frequencies = np.asarray(frequencies_hz, dtype=float).ravel()
    omega = 2 * np.pi * frequencies
    numerator = params.torsional_stiffness + 1j * omega * params.torsional_damping
    denominator = (
        params.torsional_stiffness
        - params.inertia * omega**2
        + 1j * omega * params.torsional_damping
    )
    response = numerator / denominator
    return np.abs(response), np.degrees(np.angle(response))


def circular_difference_degrees(observed: np.ndarray, predicted: np.ndarray) -> np.ndarray:
    return (np.asarray(observed) - np.asarray(predicted) + 180.0) % 360.0 - 180.0


def load_hoverfly_fixed_sine_data(
    min_frequency_hz: float = 10.0,
    condition_index: int = 1,
    mat_dir: Path = MAT_DIR,
) -> ModelFitData:
    data = load_mat("DATA_ea_gain_phase.mat", mat_dir)
    frequencies = np.asarray(data["stimfreqs"], dtype=float).ravel()
    keep = frequencies >= min_frequency_hz

    gain = _condition_values(data["resp_gain_mean"], condition_index)[:, keep]
    phase = _condition_values(data["resp_phase_mean"], condition_index)[:, keep]
    phase = phase.copy()
    phase[~np.isfinite(gain)] = np.nan

    return ModelFitData(
        frequencies_hz=frequencies[keep],
        gain=gain,
        phase_degrees=phase,
        min_frequency_hz=float(min_frequency_hz),
    )


def objective_for_parameters(
    stiffness: float,
    damping: float,
    data: ModelFitData,
    base_params: HeadModelParams = HeadModelParams(),
    phase_scale_degrees: float = 45.0,
) -> float:
    if stiffness <= 0 or damping <= 0:
        return float("inf")

    params = replace(
        base_params,
        torsional_stiffness=float(stiffness),
        torsional_damping=float(damping),
        stabilization_gain=0.0,
    )
    pred_gain, pred_phase = passive_frequency_response(data.frequencies_hz, params)
    obs_gain = np.abs(np.asarray(data.gain, dtype=float))
    obs_phase = np.asarray(data.phase_degrees, dtype=float)

    gain_mask = np.isfinite(obs_gain) & (obs_gain > 0) & np.isfinite(pred_gain)
    phase_mask = np.isfinite(obs_phase)
    if not gain_mask.any() and not phase_mask.any():
        return float("inf")

    residuals: list[np.ndarray] = []
    if gain_mask.any():
        pred_gain_2d = np.broadcast_to(pred_gain, obs_gain.shape)
        residuals.append(np.log(obs_gain[gain_mask]) - np.log(pred_gain_2d[gain_mask]))
    if phase_mask.any():
        pred_phase_2d = np.broadcast_to(pred_phase, obs_phase.shape)
        residuals.append(
            circular_difference_degrees(
                obs_phase[phase_mask], pred_phase_2d[phase_mask]
            )
            / phase_scale_degrees
        )
    all_residuals = np.concatenate(residuals)
    return float(np.mean(all_residuals**2))


def fit_passive_model(
    data: ModelFitData,
    initial_params: HeadModelParams = HeadModelParams(),
    stiffness_bounds: tuple[float, float] = (1e-10, 1e-6),
    damping_bounds: tuple[float, float] = (1e-12, 1e-7),
) -> ModelFitResult:
    log_bounds = (
        (np.log10(stiffness_bounds[0]), np.log10(stiffness_bounds[1])),
        (np.log10(damping_bounds[0]), np.log10(damping_bounds[1])),
    )

    def log_objective(log_params: np.ndarray) -> float:
        stiffness, damping = 10 ** np.asarray(log_params, dtype=float)
        return objective_for_parameters(stiffness, damping, data, initial_params)

    starts = _log_parameter_starts(initial_params, log_bounds)
    best = None
    for start in starts:
        fit = minimize(log_objective, start, method="L-BFGS-B", bounds=log_bounds)
        if best is None or fit.fun < best.fun:
            best = fit

    if best is None:
        raise RuntimeError("model fit did not run")

    stiffness, damping = 10 ** np.asarray(best.x, dtype=float)
    fitted_params = replace(
        initial_params,
        torsional_stiffness=float(stiffness),
        torsional_damping=float(damping),
        stabilization_gain=0.0,
    )
    baseline_objective = objective_for_parameters(
        initial_params.torsional_stiffness,
        initial_params.torsional_damping,
        data,
        initial_params,
    )
    return ModelFitResult(
        params=fitted_params,
        objective=float(best.fun),
        baseline_objective=baseline_objective,
        data=data,
    )


def fit_hoverfly_passive_model(
    min_frequency_hz: float = 10.0,
    n_bootstrap: int = 200,
    bootstrap_seed: int = 20240523,
    mat_dir: Path = MAT_DIR,
) -> ModelFitResult:
    data = load_hoverfly_fixed_sine_data(min_frequency_hz=min_frequency_hz, mat_dir=mat_dir)
    result = fit_passive_model(data)
    if n_bootstrap > 0:
        bootstrap = bootstrap_parameter_uncertainty(
            data, n_bootstrap=n_bootstrap, seed=bootstrap_seed
        )
        result = ModelFitResult(
            params=result.params,
            objective=result.objective,
            baseline_objective=result.baseline_objective,
            data=result.data,
            bootstrap=bootstrap,
        )
    return result


def bootstrap_parameter_uncertainty(
    data: ModelFitData,
    n_bootstrap: int = 200,
    seed: int = 20240523,
) -> BootstrapSummary:
    if n_bootstrap <= 0:
        return _empty_bootstrap(seed, n_bootstrap)

    rng = np.random.default_rng(seed)
    stiffness = []
    damping = []
    valid_rows = np.flatnonzero(
        np.any(np.isfinite(data.gain) & np.isfinite(data.phase_degrees), axis=1)
    )
    if valid_rows.size == 0:
        return _empty_bootstrap(seed, n_bootstrap)

    for _ in range(n_bootstrap):
        rows = rng.choice(valid_rows, size=valid_rows.size, replace=True)
        sample = ModelFitData(
            frequencies_hz=data.frequencies_hz,
            gain=data.gain[rows, :],
            phase_degrees=data.phase_degrees[rows, :],
            species=data.species,
            condition=data.condition,
            min_frequency_hz=data.min_frequency_hz,
        )
        fit = fit_passive_model(sample)
        stiffness.append(fit.params.torsional_stiffness)
        damping.append(fit.params.torsional_damping)

    return _bootstrap_summary(seed, n_bootstrap, np.asarray(stiffness), np.asarray(damping))


def sensitivity_rows(
    result: ModelFitResult,
    factors: tuple[float, ...] = (0.5, 0.75, 1.0, 1.25, 1.5, 2.0),
) -> list[dict[str, float | str]]:
    rows: list[dict[str, float | str]] = []
    optimum = result.objective
    for stiffness_factor in factors:
        for damping_factor in factors:
            stiffness = result.params.torsional_stiffness * stiffness_factor
            damping = result.params.torsional_damping * damping_factor
            objective = objective_for_parameters(stiffness, damping, result.data, result.params)
            rows.append(
                {
                    "species": result.data.species,
                    "condition": result.data.condition,
                    "min_frequency_hz": result.data.min_frequency_hz,
                    "max_frequency_hz": float(np.nanmax(result.data.frequencies_hz)),
                    "stiffness_factor": float(stiffness_factor),
                    "damping_factor": float(damping_factor),
                    "torsional_stiffness": float(stiffness),
                    "torsional_damping": float(damping),
                    "objective": float(objective),
                    "relative_objective": float(objective / optimum)
                    if optimum > 0
                    else float("nan"),
                }
            )
    return rows


def run_model_fit_analysis(
    output_dir: Path = DEFAULT_PLOTS_DIR / "analysis",
    min_frequency_hz: float = 10.0,
    n_bootstrap: int = 200,
) -> list[Path]:
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    result = fit_hoverfly_passive_model(
        min_frequency_hz=min_frequency_hz,
        n_bootstrap=n_bootstrap,
    )

    summary_path = output_dir / "model_fit_summary.csv"
    sensitivity_path = output_dir / "model_sensitivity.csv"
    _write_csv(summary_path, [_summary_row(result)])
    _write_csv(sensitivity_path, sensitivity_rows(result))
    return [summary_path, sensitivity_path]


def _condition_values(array: np.ndarray, condition_index: int) -> np.ndarray:
    arr = np.asarray(array, dtype=float)
    if arr.ndim == 3:
        selected = arr[:, :, condition_index - 1]
    elif arr.ndim == 2:
        selected = arr
    elif arr.ndim == 1:
        selected = arr[np.newaxis, :]
    else:
        raise ValueError(f"Unsupported condition array shape: {arr.shape}")
    selected = np.squeeze(selected)
    if selected.ndim == 1:
        selected = selected[np.newaxis, :]
    return selected


def _log_parameter_starts(
    params: HeadModelParams,
    log_bounds: tuple[tuple[float, float], tuple[float, float]],
) -> list[np.ndarray]:
    current = np.array(
        [np.log10(params.torsional_stiffness), np.log10(params.torsional_damping)],
        dtype=float,
    )
    midpoint = np.array([(low + high) / 2 for low, high in log_bounds], dtype=float)
    starts = [np.clip(current, *np.asarray(log_bounds).T), midpoint]
    for k_offset in (-1.0, 0.0, 1.0):
        for c_offset in (-1.0, 0.0, 1.0):
            starts.append(np.clip(current + [k_offset, c_offset], *np.asarray(log_bounds).T))
    unique = []
    for start in starts:
        if not any(np.allclose(start, previous) for previous in unique):
            unique.append(np.asarray(start, dtype=float))
    return unique


def _bootstrap_summary(
    seed: int,
    n_bootstrap: int,
    stiffness: np.ndarray,
    damping: np.ndarray,
) -> BootstrapSummary:
    return BootstrapSummary(
        seed=seed,
        n_bootstrap=n_bootstrap,
        stiffness_median=float(np.nanmedian(stiffness)),
        stiffness_low=float(np.nanpercentile(stiffness, 2.5)),
        stiffness_high=float(np.nanpercentile(stiffness, 97.5)),
        damping_median=float(np.nanmedian(damping)),
        damping_low=float(np.nanpercentile(damping, 2.5)),
        damping_high=float(np.nanpercentile(damping, 97.5)),
    )


def _empty_bootstrap(seed: int, n_bootstrap: int) -> BootstrapSummary:
    return BootstrapSummary(
        seed=seed,
        n_bootstrap=n_bootstrap,
        stiffness_median=float("nan"),
        stiffness_low=float("nan"),
        stiffness_high=float("nan"),
        damping_median=float("nan"),
        damping_low=float("nan"),
        damping_high=float("nan"),
    )


def _summary_row(result: ModelFitResult) -> dict[str, float | int | str]:
    bootstrap = result.bootstrap
    row: dict[str, float | int | str] = {
        "analysis": "passive_head_neck_plausibility_fit",
        "species": result.data.species,
        "condition": result.data.condition,
        "min_frequency_hz": result.data.min_frequency_hz,
        "max_frequency_hz": float(np.nanmax(result.data.frequencies_hz)),
        "n_flies": result.data.n_flies,
        "n_observations": result.data.n_observations,
        "torsional_stiffness": result.params.torsional_stiffness,
        "torsional_damping": result.params.torsional_damping,
        "objective": result.objective,
        "baseline_objective": result.baseline_objective,
        "bootstrap_seed": bootstrap.seed if bootstrap else "",
        "n_bootstrap": bootstrap.n_bootstrap if bootstrap else 0,
        "stiffness_bootstrap_median": bootstrap.stiffness_median
        if bootstrap
        else float("nan"),
        "stiffness_bootstrap_low": bootstrap.stiffness_low if bootstrap else float("nan"),
        "stiffness_bootstrap_high": bootstrap.stiffness_high if bootstrap else float("nan"),
        "damping_bootstrap_median": bootstrap.damping_median if bootstrap else float("nan"),
        "damping_bootstrap_low": bootstrap.damping_low if bootstrap else float("nan"),
        "damping_bootstrap_high": bootstrap.damping_high if bootstrap else float("nan"),
        "interpretation": "plausibility fit to existing data; not direct proof of passive mechanics",
    }
    return row


def _write_csv(path: Path, rows: list[dict[str, float | int | str]]) -> None:
    if not rows:
        path.write_text("", encoding="utf-8")
        return
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)
