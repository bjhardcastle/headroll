from __future__ import annotations

from pathlib import Path
from typing import Any

import numpy as np
from scipy.io import loadmat

from .config import MAT_DIR


def load_mat(filename: str | Path, mat_dir: Path = MAT_DIR) -> dict[str, Any]:
    path = filename if isinstance(filename, Path) else mat_dir / filename
    data = loadmat(path, simplify_cells=True)
    return {key: value for key, value in data.items() if not key.startswith("__")}


def as_list(value: Any) -> list[Any]:
    if value is None:
        return []
    if isinstance(value, list):
        return value
    if isinstance(value, tuple):
        return list(value)
    if isinstance(value, np.ndarray) and value.dtype == object:
        return list(value.flat)
    return [value]


def mat_len(value: Any) -> int:
    if value is None:
        return 0
    if isinstance(value, dict):
        return 1
    if isinstance(value, list | tuple):
        return len(value)
    if isinstance(value, np.ndarray) and value.dtype == object:
        return value.size
    return 1


def mat_item(value: Any, matlab_index: int) -> Any:
    if matlab_index < 1:
        raise IndexError("MATLAB-style indices are 1-based")
    if isinstance(value, dict):
        if matlab_index == 1:
            return value
        raise IndexError(matlab_index)
    if isinstance(value, list | tuple):
        return value[matlab_index - 1]
    if isinstance(value, np.ndarray) and value.dtype == object:
        return list(value.flat)[matlab_index - 1]
    if matlab_index == 1:
        return value
    raise IndexError(matlab_index)


def condition(data: dict[str, Any], matlab_index: int) -> dict[str, Any]:
    return mat_item(data["cond"], matlab_index)


def top_level_count(data: dict[str, Any], key: str) -> int:
    return mat_len(data.get(key))


def condition_count(data: dict[str, Any], key: str, fly_index: int) -> int:
    try:
        fly = mat_item(data[key], fly_index)
        return mat_len(fly.get("cond")) if isinstance(fly, dict) else 0
    except (IndexError, KeyError, AttributeError):
        return 0


def nested_freq_value(
    data: dict[str, Any],
    key: str,
    fly_index: int,
    condition_index: int,
    frequency_index: int,
    default: Any = None,
) -> Any:
    try:
        fly = mat_item(data[key], fly_index)
        cond = mat_item(fly["cond"], condition_index)
        freq = mat_item(cond["freq"], frequency_index)
    except (IndexError, KeyError, TypeError):
        return default
    if isinstance(freq, dict) and "trial" in freq:
        return freq["trial"]
    return freq


def to_float_array(value: Any) -> np.ndarray:
    if value is None:
        return np.array([], dtype=float)
    try:
        return np.asarray(value, dtype=float)
    except (TypeError, ValueError):
        return np.array([], dtype=float)


def to_trials(value: Any) -> np.ndarray:
    arr = to_float_array(value)
    if arr.size == 0:
        return np.empty((0, 0), dtype=float)
    arr = np.squeeze(arr)
    if arr.ndim == 0:
        return arr.reshape(1, 1)
    if arr.ndim == 1:
        return arr[:, np.newaxis]
    if arr.ndim == 2:
        return arr
    return arr.reshape(arr.shape[0], -1)


def framerate_for_trial(value: Any, trial_index: int) -> float:
    arr = to_float_array(value)
    if arr.size == 0:
        return float("nan")
    arr = np.squeeze(arr)
    if arr.ndim == 0:
        return float(arr)
    flat = arr.ravel()
    if trial_index < flat.size:
        return float(flat[trial_index])
    return float(flat[0])


def finite_count(value: Any) -> int:
    arr = to_float_array(value)
    if arr.size == 0:
        return 0
    return int(np.isfinite(arr).sum())


def count_flies(value: Any) -> int:
    arr = to_float_array(value)
    if arr.size == 0:
        return 0
    if arr.ndim == 0:
        return 1 if np.isfinite(arr) else 0
    return int(np.isfinite(arr).sum())
