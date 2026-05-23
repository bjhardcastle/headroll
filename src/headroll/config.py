from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
MAT_DIR = ROOT / "mat"
DEFAULT_PLOTS_DIR = ROOT / "plots"


@dataclass(frozen=True)
class PlotOptions:
    print_flag: bool = True
    errorbar_dots: bool = True
    transparent_pdf_background: bool = True
    font_family: str = "Arial"
    axis_label_font_size: float = 8
    default_marker_size: float = 10
    default_line_width: float = 0.7
    thick_line_width: float = 1.2
    chirp_errorbar: bool = True
    plotted_as_fraction_of_max_stim: float = 1.5
    modeplot: bool = True
    shaded_error: bool = True
    cycle_shaded_error: bool = False
    cycle_relative_response: bool = False
    cycle_individual_fly_data: bool = False
    bode_log_x_plot: bool = False
    bode_plot_db: bool = False
    bode_shaded_error: bool = True
    bode_relative_first: bool = False


COLORS = {
    "light_grey": (0.9, 0.9, 0.9),
    "mid_grey": (0.75, 0.75, 0.75),
    "dark_grey": (0.5, 0.5, 0.5),
    "eb": (221 / 255, 54 / 255, 24 / 255),
    "ea": (117 / 255, 120 / 255, 0 / 255),
    "tb": (56 / 255, 25 / 255, 9 / 255),
    "cv": (212 / 255, 81 / 255, 0 / 255),
    "et": (101 / 255, 73 / 255, 49 / 255),
    "model": (0.0, 0.0, 0.0),
}

PLOTNAMES = {
    "CFScycles": "cfs_cycles",
    "slipspeedPDF": "slipspeed_pdf",
    "slipspeedMode": "slipspeed_mode",
    "slipspeedMedian": "slipspeed_median",
    "chirpTimeseries": "chirp_timeseries",
    "bode": "bode",
}


@dataclass(frozen=True)
class ChirpSpec:
    fly: str
    mat_file: str
    condition: int
    color: tuple[float, float, float]


@dataclass(frozen=True)
class FixedSineSpec:
    fly: str
    fixed_file: str
    gain_file: str
    cycle_conditions: tuple[int, ...]
    slipspeed_conditions: tuple[int, int]
    bode_conditions: tuple[int, int]
    colors: dict[int, tuple[float, float, float]]
    labels: tuple[str, ...]
    roundn_for_cycles: int


CHIRP_SPECS = (
    ChirpSpec("cv", "DATA_cv_chirp.mat", 1, COLORS["cv"]),
    ChirpSpec("tb", "DATA_tb_chirp.mat", 1, COLORS["tb"]),
    ChirpSpec("ea", "DATA_ea_chirp.mat", 1, COLORS["ea"]),
    ChirpSpec("eb", "DATA_eb_chirp.mat", 1, COLORS["eb"]),
    ChirpSpec("et", "DATA_et_chirp.mat", 1, COLORS["et"]),
    ChirpSpec("model", "DATA_model_chirp.mat", 1, COLORS["model"]),
)

FIXED_SINE_SPECS = (
    FixedSineSpec(
        fly="cv",
        fixed_file="DATA_cv_fixed_sines.mat",
        gain_file="DATA_cv_gain_phase.mat",
        cycle_conditions=(1, 2),
        slipspeed_conditions=(1, 2),
        bode_conditions=(1, 2),
        colors={1: COLORS["cv"], 2: COLORS["dark_grey"]},
        labels=("intact", "no halteres"),
        roundn_for_cycles=-2,
    ),
    FixedSineSpec(
        fly="tb",
        fixed_file="DATA_tb_fixed_sines.mat",
        gain_file="DATA_tb_gain_phase.mat",
        cycle_conditions=(1, 3),
        slipspeed_conditions=(1, 3),
        bode_conditions=(1, 3),
        colors={1: COLORS["tb"], 3: COLORS["dark_grey"]},
        labels=("intact", "intact, dark", "no halteres", "no halteres, dark"),
        roundn_for_cycles=-1,
    ),
    FixedSineSpec(
        fly="ea",
        fixed_file="DATA_ea_fixed_sines.mat",
        gain_file="DATA_ea_gain_phase.mat",
        cycle_conditions=(1, 2, 3),
        slipspeed_conditions=(1, 3),
        bode_conditions=(1, 3),
        colors={1: COLORS["ea"], 2: (0.0, 0.0, 0.0), 3: COLORS["dark_grey"]},
        labels=("intact", "no ocelli", "+no halteres"),
        roundn_for_cycles=-2,
    ),
    FixedSineSpec(
        fly="model",
        fixed_file="DATA_model_fixed_sines.mat",
        gain_file="DATA_model_gain_phase.mat",
        cycle_conditions=(),
        slipspeed_conditions=(1, 1),
        bode_conditions=(1, 1),
        colors={1: COLORS["model"]},
        labels=("passive model",),
        roundn_for_cycles=0,
    ),
)
