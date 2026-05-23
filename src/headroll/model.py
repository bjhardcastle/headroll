from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.io import savemat
from scipy.signal import resample

from .config import MAT_DIR
from .io import load_mat


@dataclass(frozen=True)
class HeadModelParams:
    mass_kg: float = 10e-6
    neck_axis_to_center_m: float = 0.00025
    head_radius_m: float = 0.002
    torsional_stiffness: float = 1e-8
    torsional_damping: float = 1e-9
    head_lag_s: float = 0.005
    stabilization_gain: float = 0.0
    stimulus_amplitude_degrees: float = 30.0

    @property
    def inertia(self) -> float:
        return 2 / 3 * (self.mass_kg * self.head_radius_m**2)


@dataclass
class ModelTrace:
    time: np.ndarray
    stimulus: np.ndarray
    response: np.ndarray
    sample_rate: float
    frequency: float | None = None


def model_head_rhs(
    t: float,
    y: np.ndarray,
    params: HeadModelParams,
    stim_angle: np.ndarray,
    stim_time: np.ndarray,
    stim_velocity: np.ndarray,
    stim_velocity_time: np.ndarray,
    active_response: np.ndarray,
    active_response_time: np.ndarray,
) -> np.ndarray:
    stim = np.interp(t, stim_time, stim_angle)
    velocity = np.interp(t, stim_velocity_time, stim_velocity)
    active = np.interp(t, active_response_time, active_response)
    inertia = params.inertia
    return np.array(
        [
            y[1],
            -(params.torsional_stiffness / inertia) * y[0]
            + (params.torsional_stiffness / inertia) * stim
            - (params.torsional_damping / inertia) * y[1]
            + (params.torsional_damping / inertia) * velocity
            - (1 / inertia) * active,
        ],
        dtype=float,
    )


def sine_stimulus(
    frequency: float,
    sample_rate: float,
    params: HeadModelParams = HeadModelParams(),
) -> tuple[np.ndarray, np.ndarray]:
    t_max = max(20 / frequency, 10)
    samples = int(2 * t_max * sample_rate)
    time = np.linspace(-t_max, t_max, samples)
    stim = params.stimulus_amplitude_degrees * np.sin(frequency * 2 * np.pi * time)
    return time, stim


def chirp_stimulus(
    sample_rate: int = 800,
    mat_dir: Path = MAT_DIR,
) -> tuple[np.ndarray, np.ndarray]:
    data = load_mat(f"chirp_{sample_rate}.mat", mat_dir)
    stim = np.asarray(data["x"], dtype=float).ravel()
    padded = np.r_[np.zeros(sample_rate), stim, np.zeros(sample_rate)]
    time = np.linspace(-1, 11, padded.size)
    return time, padded


def simulate_trace(
    stim_time: np.ndarray,
    stim_angle: np.ndarray,
    sample_rate: float,
    frequency: float | None = None,
    params: HeadModelParams = HeadModelParams(),
) -> ModelTrace:
    dt = 1 / sample_rate
    stim_velocity = np.diff(stim_angle) / dt
    stim_velocity_time = np.linspace(stim_time[0], stim_time[-1], stim_velocity.size)
    shift = int(np.ceil(params.head_lag_s * sample_rate))
    active = np.roll(params.stabilization_gain * stim_angle, shift)
    solution = solve_ivp(
        lambda t, y: model_head_rhs(
            t,
            y,
            params,
            stim_angle,
            stim_time,
            stim_velocity,
            stim_velocity_time,
            active,
            stim_time,
        ),
        (float(stim_time[0]), float(stim_time[-1])),
        y0=np.array([0.0, stim_velocity[min(int(sample_rate), stim_velocity.size - 1)]]),
        t_eval=stim_time,
        rtol=1e-6,
        atol=1e-8,
    )
    return ModelTrace(
        time=solution.t,
        stimulus=stim_angle,
        response=solution.y[0],
        sample_rate=sample_rate,
        frequency=frequency,
    )


def simulate_fixed_sines(
    params: HeadModelParams = HeadModelParams(),
) -> list[ModelTrace]:
    frequencies = [0.1, 1, 3, 6, 10, 15, 20, 25]
    sample_rates = [500, 500, 500, 500, 1000, 1000, 1000, 1000]
    traces = []
    for frequency, sample_rate in zip(frequencies, sample_rates, strict=True):
        time, stim = sine_stimulus(frequency, sample_rate, params)
        trace = simulate_trace(time, stim, sample_rate, frequency, params)
        positive = trace.time > 0
        traces.append(
            ModelTrace(
                time=trace.time[positive],
                stimulus=trace.stimulus[positive],
                response=trace.response[positive] - np.mean(trace.response[positive]),
                sample_rate=sample_rate,
                frequency=frequency,
            )
        )
    return traces


def simulate_chirp(
    params: HeadModelParams = HeadModelParams(),
    mat_dir: Path = MAT_DIR,
) -> tuple[ModelTrace, np.ndarray]:
    sample_rate = 800
    time, stim = chirp_stimulus(sample_rate, mat_dir)
    trace = simulate_trace(time, stim, sample_rate, None, params)
    in_window = (trace.time > 0) & (trace.time <= 10)
    response = trace.response[in_window]
    refstim = resample(stim[sample_rate:-sample_rate], response.size)
    return (
        ModelTrace(
            time=trace.time[in_window],
            stimulus=stim[sample_rate:-sample_rate],
            response=response,
            sample_rate=response.size / 10,
        ),
        refstim,
    )


def save_model_mat_files(
    output_dir: Path = MAT_DIR,
    params: HeadModelParams = HeadModelParams(),
    source_mat_dir: Path = MAT_DIR,
) -> list[Path]:
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    fixed = simulate_fixed_sines(params)
    chirp, refstim = simulate_chirp(params, source_mat_dir)

    fixed_path = output_dir / "DATA_model_fixed_sines.mat"
    chirp_path = output_dir / "DATA_model_chirp.mat"
    savemat(
        fixed_path,
        {
            "stimfreqs": np.array([trace.frequency for trace in fixed], dtype=float),
            "headroll": {
                "cond": {
                    "freq": [
                        {"trial": trace.response.reshape(-1, 1)}
                        for trace in fixed
                    ]
                }
            },
            "stims": {
                "cond": {
                    "freq": [
                        {"trial": trace.stimulus[: trace.response.size].reshape(-1, 1)}
                        for trace in fixed
                    ]
                }
            },
            "framerates": {
                "cond": {
                    "freq": [{"trial": trace.sample_rate} for trace in fixed]
                }
            },
        },
    )
    savemat(
        chirp_path,
        {
            "cond": {
                "mean": chirp.response,
                "flymeans": np.empty((0,)),
                "framerates": chirp.sample_rate,
                "flies": np.empty((0,)),
                "stimfreqs": 51,
            },
            "refstim": refstim,
        },
    )
    return [fixed_path, chirp_path]
