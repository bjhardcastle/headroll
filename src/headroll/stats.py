from __future__ import annotations

import warnings
from dataclasses import dataclass

import numpy as np


def roundn(values: np.ndarray | float, power: int) -> np.ndarray:
    return np.round(values, decimals=-power)


def nanmean(values: np.ndarray, axis: int | None = None) -> np.ndarray:
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", category=RuntimeWarning)
        return np.nanmean(values, axis=axis)


def nanmedian(values: np.ndarray, axis: int | None = None) -> np.ndarray:
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", category=RuntimeWarning)
        return np.nanmedian(values, axis=axis)


def nanstd_matlab(values: np.ndarray, axis: int | None = None) -> np.ndarray:
    arr = np.asarray(values, dtype=float)
    count = np.sum(np.isfinite(arr), axis=axis)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", category=RuntimeWarning)
        out = np.nanstd(arr, axis=axis, ddof=1)
    out = np.asarray(out)
    out = np.where(count == 0, np.nan, out)
    out = np.where(count == 1, 0.0, out)
    return out


def sem(values: np.ndarray, axis: int = 0) -> np.ndarray:
    arr = np.asarray(values, dtype=float)
    count = np.sum(np.isfinite(arr), axis=axis)
    return np.divide(
        nanstd_matlab(arr, axis=axis),
        np.sqrt(count),
        out=np.full_like(np.asarray(count, dtype=float), np.nan, dtype=float),
        where=count > 0,
    )


def circular_mean(alpha: np.ndarray, axis: int = 0) -> np.ndarray:
    arr = np.asarray(alpha, dtype=float)
    valid = np.isfinite(arr)
    result = np.nansum(np.where(valid, np.exp(1j * arr), 0.0), axis=axis)
    count = np.sum(valid, axis=axis)
    mu = np.angle(result)
    return np.where(count == 0, np.nan, mu)


def circular_r(alpha: np.ndarray, axis: int = 0) -> np.ndarray:
    arr = np.asarray(alpha, dtype=float)
    valid = np.isfinite(arr)
    weighted = np.where(valid, np.exp(1j * arr), 0.0)
    count = np.sum(valid, axis=axis)
    resultant = np.abs(np.sum(weighted, axis=axis))
    return np.divide(
        resultant,
        count,
        out=np.full_like(np.asarray(resultant, dtype=float), np.nan, dtype=float),
        where=count > 0,
    )


def circular_std(alpha: np.ndarray, axis: int = 0) -> np.ndarray:
    r = circular_r(alpha, axis=axis)
    return np.sqrt(2 * (1 - r))


def fit_sine(raw_trace: np.ndarray, period: float) -> np.ndarray:
    raw = np.asarray(raw_trace, dtype=float).ravel()
    t = np.arange(1, raw.size + 1, dtype=float)
    x = np.column_stack(
        [
            np.ones_like(t),
            np.cos((2 * np.pi / period) * t),
            np.sin((2 * np.pi / period) * t),
        ]
    )
    beta, *_ = np.linalg.lstsq(x, raw, rcond=None)
    return x @ beta


@dataclass(frozen=True)
class GainPhaseResult:
    gain: float
    phase_degrees: float
    gain_std: float
    phase_std_degrees: float
    step_g: np.ndarray
    resp_cycles: np.ndarray
    rel_resp_cycles: np.ndarray
    stim_cycles: np.ndarray


def calc_gain_phase(
    stim: np.ndarray,
    resp: np.ndarray,
    rel_resp: np.ndarray,
    resp_used: np.ndarray,
    sample_rate: float,
    stim_frequency: float,
    bode_relative_first: bool = False,
) -> GainPhaseResult:
    stim = np.asarray(stim, dtype=float).ravel()
    resp = np.asarray(resp, dtype=float).ravel()
    rel_resp = np.asarray(rel_resp, dtype=float).ravel()
    resp_used = np.asarray(resp_used, dtype=float).ravel()

    stim_period = sample_rate / stim_frequency
    cycle_len = int(round(stim_period))
    if cycle_len <= 1:
        raise ValueError("sample_rate / stim_frequency must be greater than one sample")

    num_steps = int(np.floor(stim.size / cycle_len)) - 1
    if stim.size == int(round(stim_period)):
        num_steps = 1
    if num_steps < 1:
        raise ValueError("not enough samples for one analyzable cycle")

    phases = []
    gains = []
    step_g = []
    resp_cycles = []
    rel_resp_cycles = []
    stim_cycles = []

    for step in range(num_steps):
        base = int(round(step * stim_period))
        stim_win = stim[base : base + cycle_len]
        if stim_win.size != cycle_len:
            continue
        stim_win = stim_win - np.nanmean(stim_win)

        corr_est = []
        saved_resp = None
        saved_rel = None
        for lag in range(cycle_len):
            start = int(round(step * stim_period + lag))
            resp_win = resp[start : start + cycle_len]
            rel_win = rel_resp[start : start + cycle_len]
            used_win = resp_used[start : start + cycle_len]
            if min(resp_win.size, rel_win.size, used_win.size) != cycle_len:
                corr_est.append(np.nan)
                continue

            resp_centered = resp_win - np.nanmean(resp_win)
            rel_centered = rel_win - np.nanmean(rel_win)
            if lag == 0:
                saved_resp = resp_centered
                saved_rel = rel_centered

            used_centered = used_win - np.nanmean(used_win)
            if not bode_relative_first:
                used_centered = -(stim_win - used_centered)
                used_centered = used_centered - np.nanmean(used_centered)
            corr_est.append(float(np.dot(stim_win, used_centered)))

        if not np.isfinite(corr_est).any():
            continue
        phase_index = int(np.nanargmax(corr_est))
        phase = phase_index / stim_period * 2 * np.pi
        if not bode_relative_first:
            phase = -phase

        aligned_start = int(round(step * stim_period + phase_index))
        aligned = resp_used[aligned_start : aligned_start + cycle_len]
        if aligned.size != cycle_len:
            continue
        if not bode_relative_first:
            aligned = stim_win - aligned
        aligned = aligned - np.nanmean(aligned)

        denom = float(np.dot(stim_win, stim_win))
        gain = float(np.dot(aligned, stim_win) / denom) if denom else float("nan")
        phases.append(phase)
        gains.append(gain)
        step_g.append(gain * np.exp(1j * phase))
        stim_cycles.append(stim_win)
        resp_cycles.append(saved_resp if saved_resp is not None else np.full(cycle_len, np.nan))
        rel_resp_cycles.append(saved_rel if saved_rel is not None else np.full(cycle_len, np.nan))

    phases_arr = np.asarray(phases, dtype=float)
    gains_arr = np.asarray(gains, dtype=float)
    return GainPhaseResult(
        gain=float(nanmean(gains_arr)),
        phase_degrees=float(np.degrees(circular_mean(phases_arr, axis=0))),
        gain_std=float(nanstd_matlab(gains_arr, axis=0)),
        phase_std_degrees=float(np.degrees(circular_std(phases_arr, axis=0))),
        step_g=np.asarray(step_g, dtype=complex),
        resp_cycles=np.asarray(resp_cycles, dtype=float).T,
        rel_resp_cycles=np.asarray(rel_resp_cycles, dtype=float).T,
        stim_cycles=np.asarray(stim_cycles, dtype=float).T,
    )
