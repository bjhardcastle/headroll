from __future__ import annotations

import zlib
from pathlib import Path
from typing import Iterable

import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu

from .config import CHIRP_SPECS, DEFAULT_PLOTS_DIR, FIXED_SINE_SPECS, FixedSineSpec
from .io import (
    condition,
    count_flies,
    framerate_for_trial,
    load_mat,
    mat_len,
    nested_freq_value,
    to_float_array,
    to_trials,
)

DEFAULT_ANALYSIS_DIR = DEFAULT_PLOTS_DIR / "analysis"
BOOTSTRAP_SEED = 20260523
STABILIZATION_FRAME = "thorax_relative_stabilization"
HEAD_FRAME = "head_camera_frame"


def run_revision_analysis(output_dir: Path = DEFAULT_ANALYSIS_DIR) -> list[Path]:
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    frequency_response = fixed_sine_frequency_response()
    tracking = tracking_error_table(frequency_response)
    stats = intact_vs_haltereless_stats(frequency_response)
    metadata = dataset_metadata()
    fidelity = stimulus_fidelity()

    tables = {
        "dataset_metadata.csv": metadata,
        "fixed_sine_frequency_response.csv": frequency_response,
        "tracking_error.csv": tracking,
        "intact_vs_haltereless_stats.csv": stats,
        "stimulus_fidelity.csv": fidelity,
    }

    paths: list[Path] = []
    for filename, table in tables.items():
        path = output_dir / filename
        table.to_csv(path, index=False)
        paths.append(path)
    return paths


def fixed_sine_frequency_response() -> pd.DataFrame:
    rows: list[dict[str, object]] = []
    for spec in FIXED_SINE_SPECS:
        gain_data = load_mat(spec.gain_file)
        fixed_data = load_mat(spec.fixed_file)
        frequencies = to_float_array(gain_data["stimfreqs"]).ravel().astype(float)
        fly_ids = to_float_array(fixed_data.get("flies")).ravel()

        for condition_index in _fixed_condition_indices(spec):
            gains = _condition_matrix(gain_data["resp_gain_mean"], condition_index, frequencies.size)
            phases = _condition_matrix(gain_data["resp_phase_mean"], condition_index, frequencies.size)
            provenance = (
                "per_fly_gain_phase_mat"
                if spec.fly != "model" and gains.shape[0] > 1
                else "aggregate_gain_phase_mat"
            )
            for row_index in range(gains.shape[0]):
                fly_id = fly_ids[row_index] if row_index < fly_ids.size else np.nan
                for frequency_index, frequency in enumerate(frequencies, start=1):
                    signed_gain = gains[row_index, frequency_index - 1]
                    phase = phases[row_index, frequency_index - 1]
                    stabilization_response = conventional_complex_response(signed_gain, phase)
                    rows.append(
                        _frequency_response_row(
                            spec=spec,
                            condition_index=condition_index,
                            fly_row_index=row_index + 1,
                            fly_id=fly_id,
                            frequency=frequency,
                            frequency_index=frequency_index,
                            complex_response=stabilization_response,
                            coordinate_frame=STABILIZATION_FRAME,
                            provenance=provenance,
                            source_mat_file=spec.gain_file,
                        )
                    )
                    rows.append(
                        _frequency_response_row(
                            spec=spec,
                            condition_index=condition_index,
                            fly_row_index=row_index + 1,
                            fly_id=fly_id,
                            frequency=frequency,
                            frequency_index=frequency_index,
                            complex_response=1 - stabilization_response
                            if np.isfinite(stabilization_response)
                            else complex(np.nan, np.nan),
                            coordinate_frame=HEAD_FRAME,
                            provenance=f"derived_from_{provenance}",
                            source_mat_file=spec.gain_file,
                        )
                    )
    return pd.DataFrame(rows)


def tracking_error_table(frequency_response: pd.DataFrame) -> pd.DataFrame:
    performance_response = frequency_response[
        frequency_response["coordinate_frame"] == STABILIZATION_FRAME
    ]
    table = performance_response[
        [
            "species",
            "condition_index",
            "condition_label",
            "fly_row_index",
            "fly_id",
            "frequency",
            "frequency_index",
            "gain_magnitude",
            "phase_degrees",
            "coordinate_frame",
            "row_provenance",
            "source_mat_file",
        ]
    ].copy()
    table["tracking_error"] = tracking_error(
        table["gain_magnitude"].to_numpy(dtype=float),
        table["phase_degrees"].to_numpy(dtype=float),
    )
    table["error_definition"] = "sqrt(1 + gain^2 - 2*gain*cos(phase_rad))"
    return table


def intact_vs_haltereless_stats(frequency_response: pd.DataFrame) -> pd.DataFrame:
    tracking = tracking_error_table(frequency_response)
    performance_response = frequency_response[
        frequency_response["coordinate_frame"] == STABILIZATION_FRAME
    ]
    merged = performance_response.merge(
        tracking[
            [
                "species",
                "condition_index",
                "fly_row_index",
                "frequency_index",
                "tracking_error",
            ]
        ],
        on=["species", "condition_index", "fly_row_index", "frequency_index"],
        how="left",
    )

    metric_columns = {
        "gain_magnitude": "gain_magnitude",
        "phase_degrees": "phase_degrees",
        "tracking_error": "tracking_error",
    }
    rows: list[dict[str, object]] = []

    for spec in FIXED_SINE_SPECS:
        if spec.fly not in {"cv", "tb", "ea"}:
            continue
        intact_condition, haltereless_condition = spec.bode_conditions
        species_data = merged[merged["species"] == spec.fly]
        for frequency in sorted(species_data["frequency"].dropna().unique()):
            frequency_data = species_data[np.isclose(species_data["frequency"], frequency)]
            for metric, column in metric_columns.items():
                intact = frequency_data[frequency_data["condition_index"] == intact_condition][column].to_numpy(
                    dtype=float
                )
                haltereless = frequency_data[frequency_data["condition_index"] == haltereless_condition][
                    column
                ].to_numpy(dtype=float)
                intact = intact[np.isfinite(intact)]
                haltereless = haltereless[np.isfinite(haltereless)]
                p_value = _mannwhitney_pvalue(intact, haltereless)
                ci_low, ci_high = bootstrap_mean_diff_ci(
                    intact,
                    haltereless,
                    seed=_stable_seed(spec.fly, str(frequency), metric),
                )
                rows.append(
                    {
                        "species": spec.fly,
                        "frequency": frequency,
                        "metric": metric,
                        "intact_condition_index": intact_condition,
                        "haltereless_condition_index": haltereless_condition,
                        "intact_condition_label": _condition_label(spec, intact_condition),
                        "haltereless_condition_label": _condition_label(spec, haltereless_condition),
                        "n_intact": intact.size,
                        "n_haltereless": haltereless.size,
                        "mean_intact": _finite_mean(intact),
                        "mean_haltereless": _finite_mean(haltereless),
                        "mean_difference": _finite_mean(intact) - _finite_mean(haltereless),
                        "effect_size": cliffs_delta(intact, haltereless),
                        "ci_low": ci_low,
                        "ci_high": ci_high,
                        "p_uncorrected": p_value,
                    }
                )

    table = pd.DataFrame(rows)
    if table.empty:
        table["p_holm"] = []
        return table

    table["p_holm"] = np.nan
    for (_, metric), group in table.groupby(["species", "metric"], sort=False):
        adjusted = holm_adjusted_pvalues(group["p_uncorrected"].to_numpy(dtype=float))
        table.loc[group.index, "p_holm"] = adjusted
    return table


def stimulus_fidelity() -> pd.DataFrame:
    rows: list[dict[str, object]] = []
    for spec in FIXED_SINE_SPECS:
        data = load_mat(spec.fixed_file)
        frequencies = to_float_array(data["stimfreqs"]).ravel().astype(float)
        n_rows = max(mat_len(data.get("stims")), 1)

        for condition_index in _fixed_condition_indices(spec):
            for frequency_index, frequency in enumerate(frequencies, start=1):
                sample_rates: list[float] = []
                amplitudes: list[float] = []
                fft_peaks: list[float] = []
                fly_rows: set[int] = set()
                trial_count = 0

                for fly_index in range(1, n_rows + 1):
                    trials = to_trials(nested_freq_value(data, "stims", fly_index, condition_index, frequency_index))
                    framerates = nested_freq_value(data, "framerates", fly_index, condition_index, frequency_index)
                    if trials.size == 0:
                        continue
                    for trial_index in range(trials.shape[1]):
                        trace = np.asarray(trials[:, trial_index], dtype=float)
                        if not np.isfinite(trace).any():
                            continue
                        trial_count += 1
                        fly_rows.add(fly_index)
                        sample_rate = framerate_for_trial(framerates, trial_index)
                        if np.isfinite(sample_rate):
                            sample_rates.append(sample_rate)
                        amplitudes.append(_half_peak_to_peak(trace))
                        peak = _fft_peak_frequency(trace, sample_rate)
                        if np.isfinite(peak):
                            fft_peaks.append(peak)

                if trial_count == 0:
                    continue
                peak_frequency = _finite_median(fft_peaks)
                rows.append(
                    {
                        "species": spec.fly,
                        "condition_index": condition_index,
                        "condition_label": _condition_label(spec, condition_index),
                        "frequency": frequency,
                        "frequency_index": frequency_index,
                        "sample_rate_min": _finite_min(sample_rates),
                        "sample_rate_median": _finite_median(sample_rates),
                        "sample_rate_max": _finite_max(sample_rates),
                        "trial_count": trial_count,
                        "fly_row_count": len(fly_rows),
                        "measured_stimulus_amplitude_mean": _finite_mean(amplitudes),
                        "measured_stimulus_amplitude_median": _finite_median(amplitudes),
                        "fft_peak_frequency_median": peak_frequency,
                        "fft_peak_frequency_error_median": peak_frequency - frequency
                        if np.isfinite(peak_frequency) and np.isfinite(frequency)
                        else np.nan,
                        "source_mat_file": spec.fixed_file,
                    }
                )
    return pd.DataFrame(rows)


def dataset_metadata() -> pd.DataFrame:
    rows: list[dict[str, object]] = []
    for spec in FIXED_SINE_SPECS:
        data = load_mat(spec.fixed_file)
        frequencies = to_float_array(data.get("stimfreqs")).ravel()
        frame_rates = _fixed_frame_rates(data, spec)
        rows.append(
            {
                "dataset_type": "fixed_sine",
                "species": spec.fly,
                "source_mat_file": spec.fixed_file,
                "fly_count": count_flies(data.get("flies")),
                "condition_count": len(_fixed_condition_indices(spec)),
                "trial_count": _fixed_trial_count(data, spec),
                "frequency_count": int(np.isfinite(frequencies).sum()),
                "frame_rate_min": _finite_min(frame_rates),
                "frame_rate_max": _finite_max(frame_rates),
                "illustrative_n1": False,
            }
        )

    for spec in CHIRP_SPECS:
        data = load_mat(spec.mat_file)
        cond = condition(data, spec.condition)
        fly_count = count_flies(cond.get("flies"))
        frame_rates = to_float_array(cond.get("framerates")).ravel()
        rows.append(
            {
                "dataset_type": "chirp",
                "species": spec.fly,
                "source_mat_file": spec.mat_file,
                "fly_count": fly_count,
                "condition_count": mat_len(data.get("cond")),
                "trial_count": fly_count,
                "frequency_count": int(to_float_array(cond.get("stimfreqs")).ravel()[0])
                if to_float_array(cond.get("stimfreqs")).size
                else np.nan,
                "frame_rate_min": _finite_min(frame_rates),
                "frame_rate_max": _finite_max(frame_rates),
                "illustrative_n1": bool(spec.fly == "et" and fly_count == 1),
            }
        )
    return pd.DataFrame(rows)


def tracking_error(gain_magnitude: np.ndarray | float, phase_degrees: np.ndarray | float) -> np.ndarray | float:
    gain = np.asarray(gain_magnitude, dtype=float)
    phase = np.radians(np.asarray(phase_degrees, dtype=float))
    expression = 1 + gain**2 - 2 * gain * np.cos(phase)
    valid = np.isfinite(gain) & np.isfinite(phase)
    result = np.where(valid, np.sqrt(np.maximum(expression, 0)), np.nan)
    return float(result) if result.ndim == 0 else result


def conventional_complex_response(signed_gain: float, phase_degrees: float) -> complex:
    if not np.isfinite(signed_gain) or not np.isfinite(phase_degrees):
        return complex(np.nan, np.nan)
    return complex(float(signed_gain) * np.exp(1j * np.radians(float(phase_degrees))))


def _frequency_response_row(
    *,
    spec: FixedSineSpec,
    condition_index: int,
    fly_row_index: int,
    fly_id: float,
    frequency: float,
    frequency_index: int,
    complex_response: complex,
    coordinate_frame: str,
    provenance: str,
    source_mat_file: str,
) -> dict[str, object]:
    magnitude = float(np.abs(complex_response)) if np.isfinite(complex_response) else np.nan
    phase_degrees = (
        float(np.degrees(np.angle(complex_response)))
        if np.isfinite(complex_response)
        else np.nan
    )
    return {
        "species": spec.fly,
        "condition_index": condition_index,
        "condition_label": _condition_label(spec, condition_index),
        "fly_row_index": fly_row_index,
        "fly_id": fly_id,
        "frequency": frequency,
        "frequency_index": frequency_index,
        "gain_magnitude": magnitude,
        "phase_degrees": phase_degrees,
        "complex_real": float(np.real(complex_response)),
        "complex_imag": float(np.imag(complex_response)),
        "coordinate_frame": coordinate_frame,
        "row_provenance": provenance,
        "source_mat_file": source_mat_file,
    }


def holm_adjusted_pvalues(p_values: Iterable[float]) -> np.ndarray:
    p = np.asarray(list(p_values), dtype=float)
    adjusted = np.full(p.shape, np.nan, dtype=float)
    finite_indices = np.flatnonzero(np.isfinite(p))
    if finite_indices.size == 0:
        return adjusted

    order = finite_indices[np.argsort(p[finite_indices])]
    sorted_p = p[order]
    m = sorted_p.size
    running_max = 0.0
    for rank, original_index in enumerate(order):
        candidate = min((m - rank) * sorted_p[rank], 1.0)
        running_max = max(running_max, candidate)
        adjusted[original_index] = running_max
    return adjusted


def cliffs_delta(first: np.ndarray, second: np.ndarray) -> float:
    first = np.asarray(first, dtype=float)
    second = np.asarray(second, dtype=float)
    first = first[np.isfinite(first)]
    second = second[np.isfinite(second)]
    if first.size == 0 or second.size == 0:
        return np.nan
    comparisons = first[:, np.newaxis] - second[np.newaxis, :]
    return float((np.sum(comparisons > 0) - np.sum(comparisons < 0)) / comparisons.size)


def bootstrap_mean_diff_ci(
    first: np.ndarray,
    second: np.ndarray,
    *,
    n_boot: int = 1000,
    seed: int = BOOTSTRAP_SEED,
) -> tuple[float, float]:
    first = np.asarray(first, dtype=float)
    second = np.asarray(second, dtype=float)
    first = first[np.isfinite(first)]
    second = second[np.isfinite(second)]
    if first.size == 0 or second.size == 0:
        return np.nan, np.nan
    rng = np.random.default_rng(seed)
    first_samples = rng.choice(first, size=(n_boot, first.size), replace=True)
    second_samples = rng.choice(second, size=(n_boot, second.size), replace=True)
    diffs = np.mean(first_samples, axis=1) - np.mean(second_samples, axis=1)
    low, high = np.percentile(diffs, [2.5, 97.5])
    return float(low), float(high)


def _condition_matrix(array: np.ndarray, condition_index: int, n_freqs: int) -> np.ndarray:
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


def _fixed_condition_indices(spec: FixedSineSpec) -> tuple[int, ...]:
    return tuple(range(1, len(spec.labels) + 1))


def _condition_label(spec: FixedSineSpec, condition_index: int) -> str:
    if 1 <= condition_index <= len(spec.labels):
        return spec.labels[condition_index - 1]
    return f"condition {condition_index}"


def _mannwhitney_pvalue(first: np.ndarray, second: np.ndarray) -> float:
    if first.size == 0 or second.size == 0:
        return np.nan
    return float(mannwhitneyu(first, second, alternative="two-sided", method="asymptotic").pvalue)


def _stable_seed(*parts: str) -> int:
    payload = "|".join(parts).encode("utf-8")
    return BOOTSTRAP_SEED + zlib.crc32(payload)


def _fixed_trial_count(data: dict[str, object], spec: FixedSineSpec) -> int:
    count = 0
    frequencies = to_float_array(data.get("stimfreqs")).ravel()
    n_rows = max(mat_len(data.get("stims")), 1)
    for condition_index in _fixed_condition_indices(spec):
        for frequency_index in range(1, frequencies.size + 1):
            for fly_index in range(1, n_rows + 1):
                trials = to_trials(nested_freq_value(data, "stims", fly_index, condition_index, frequency_index))
                if trials.size:
                    count += int(np.isfinite(trials).any(axis=0).sum())
    return count


def _fixed_frame_rates(data: dict[str, object], spec: FixedSineSpec) -> list[float]:
    frame_rates: list[float] = []
    frequencies = to_float_array(data.get("stimfreqs")).ravel()
    n_rows = max(mat_len(data.get("framerates")), 1)
    for condition_index in _fixed_condition_indices(spec):
        for frequency_index in range(1, frequencies.size + 1):
            for fly_index in range(1, n_rows + 1):
                raw = nested_freq_value(data, "framerates", fly_index, condition_index, frequency_index)
                values = to_float_array(raw).ravel()
                frame_rates.extend(float(value) for value in values[np.isfinite(values)])
    return frame_rates


def _half_peak_to_peak(trace: np.ndarray) -> float:
    finite = np.asarray(trace, dtype=float)
    finite = finite[np.isfinite(finite)]
    if finite.size == 0:
        return np.nan
    return float((np.max(finite) - np.min(finite)) / 2)


def _fft_peak_frequency(trace: np.ndarray, sample_rate: float) -> float:
    if not np.isfinite(sample_rate) or sample_rate <= 0:
        return np.nan
    finite = np.asarray(trace, dtype=float)
    finite = finite[np.isfinite(finite)]
    if finite.size < 3:
        return np.nan
    centered = finite - np.mean(finite)
    spectrum = np.abs(np.fft.rfft(centered))
    if spectrum.size <= 1:
        return np.nan
    peak_index = int(np.argmax(spectrum[1:]) + 1)
    frequencies = np.fft.rfftfreq(finite.size, d=1 / sample_rate)
    return float(frequencies[peak_index])


def _finite_mean(values: Iterable[float]) -> float:
    arr = np.asarray(list(values), dtype=float)
    arr = arr[np.isfinite(arr)]
    return float(np.mean(arr)) if arr.size else np.nan


def _finite_median(values: Iterable[float]) -> float:
    arr = np.asarray(list(values), dtype=float)
    arr = arr[np.isfinite(arr)]
    return float(np.median(arr)) if arr.size else np.nan


def _finite_min(values: Iterable[float]) -> float:
    arr = np.asarray(list(values), dtype=float)
    arr = arr[np.isfinite(arr)]
    return float(np.min(arr)) if arr.size else np.nan


def _finite_max(values: Iterable[float]) -> float:
    arr = np.asarray(list(values), dtype=float)
    arr = arr[np.isfinite(arr)]
    return float(np.max(arr)) if arr.size else np.nan
