# Headroll

This repository contains the processed data (`mat/*.mat`) and Python tools for
regenerating the plots from the manuscript. The project is managed with
[uv](https://docs.astral.sh/uv/).

## Setup

```sh
uv sync
```

## Regenerate Plots

```sh
uv run headroll plots
```

The command writes PNG and PDF outputs to `plots/png/` and `plots/pdf/`, and
writes Bode statistics tables to `plots/`.

You can run a subset of the workflow:

```sh
uv run headroll plots --only chirp
uv run headroll plots --only cycles
uv run headroll plots --only slipspeed
uv run headroll plots --only bode
uv run headroll stats
```

For compatibility with the old MATLAB entrypoint, this also works:

```sh
uv run python make_plots.py
```

## Notes On Source Data

The original MATLAB `remake_*.m` scripts referenced an external `Thesis_data/`
tree that is not included in this repository. The Python workflow therefore
rebuilds figures from the processed `.mat` files that are included here. The
passive head model has been ported and can regenerate the model `.mat` files:

```sh
uv run headroll model
```
