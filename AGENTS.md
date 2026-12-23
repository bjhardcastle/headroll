# Agent Brief

## Repo

`headroll` = Python tools + processed data for fly head-roll manuscript plots/revision analyses.

- Root: `/Users/benh/github/headroll`
- Manuscript sibling repo: `/Users/benh/github/headroll-manuscript`
- Reviews: `REVIEWS.md`
- Current revision plan: `REVISION_PLAN.md`

## Stack

- Python package under `src/headroll`
- Managed by `uv`
- Main deps: `numpy`, `scipy`, `pandas`, `matplotlib`, `openpyxl`
- Tests: `pytest`
- Data: processed MATLAB `.mat` files under `mat/`
- Outputs: `plots/`, with `png/`, `pdf/`, stats tables

## Commands

```sh
uv sync
uv run pytest
uv run headroll plots
uv run headroll plots --only chirp
uv run headroll plots --only cycles
uv run headroll plots --only slipspeed
uv run headroll plots --only bode
uv run headroll stats
uv run headroll model
```

Legacy entrypoint:

```sh
uv run python make_plots.py
```

## Package Map

- `src/headroll/config.py`: paths, plot opts, species/spec configs, colors.
- `src/headroll/io.py`: MATLAB `.mat` loaders + nested MATLAB-struct helpers.
- `src/headroll/stats.py`: MATLAB-like stats, circular stats, sine/gain-phase helpers.
- `src/headroll/plots.py`: plot generation, slip-speed analysis, Bode stats export.
- `src/headroll/model.py`: passive head-neck model + model `.mat` generation.
- `src/headroll/cli.py`: `headroll plots|stats|model`.
- `tests/test_headroll.py`: regression tests for loaders, plots, stats, figure output.

## Data Facts

Included `.mat` files are processed data. Raw `Thesis_data/` tree absent.

Fixed-sine species in current code:

- `cv`: blowfly, conditions intact/no halteres.
- `tb`: horsefly, conditions include intact/dark/no halteres/no halteres dark.
- `ea`: hoverfly, conditions intact/no ocelli/+no halteres.
- `model`: passive model outputs.

Chirp species:

- `cv`, `tb`, `ea`, `eb`, `et`, `model`.
- `et` chirp has `n=1`; treat illustrative only.

Known frame-rate ranges from processed fixed-sine metadata:

- `cv`: 50-1200 fps.
- `tb`: 100-1000 fps.
- `ea`: 100-1200 fps.
- model: 500-1000 fps.

Chirp frame rates:

- `cv`, `tb`, `eb`, `et`: 800 fps.
- `ea`: 1200 fps.
- model: 960 fps.

## Reviewer-Driven Work

High-priority:

- Add more quant/stat analysis.
- Avoid overclaiming passive mechanism as demonstrated.
- Replace/clarify "inertial damping" phrase.
- Avoid "hybrid control system" engineering ambiguity.
- Use conventional nonnegative gain magnitude + phase.
- Add thorax-relative head-control metrics.
- Add tracking error per Windsor & Taylor 2017.
- Fit passive model stiffness/damping to existing hoverfly data.
- Add sensitivity sweeps for model params.
- Consider simple active-feedback/latency alternative model.
- Treat `E. tenax` `n=1` as preliminary/illustrative.
- Quantify or demote head-wobble claims.
- Report frame-rate mins and reconstructable exclusion/sample metadata.

## Manuscript Repo

Path: `/Users/benh/github/headroll-manuscript`

Git initialized there. Separate from `headroll`.

Important files:

- `main.tex`: main manuscript narrative.
- `methods.tex`: Materials and methods.
- `sub/section/titlepage.tex`: title/authors/abstract wrapper.
- `sub/section/abstract.tex`: abstract text.
- `sub/section/sigstatement.tex`: significance statement.
- `sub/figs/*.tex`: figure captions.
- `paperpile.bib`: bibliography.

Likely manuscript edits:

- Title -> cautious, e.g. "High-speed gaze stabilization in hoverflies can be explained by passive head-neck mechanics."
- Abstract/significance -> simulations support plausibility, not direct proof.
- Results Bode section -> conventional gain, phase, relative frame, tracking error, stats.
- Model section -> fitted params + sensitivity, cautious conclusion.
- Discussion/limitations -> direct passive-mechanics experiment absent; no anesthetized/manual displacement data.
- Captions -> SD vs SEM, "green/yellow trace", "replotted", stats wording.

## Git Notes

`headroll` repo currently tracks code/data plan work. `headroll-manuscript` is separate git repo with all files initially untracked unless committed later.

Never revert user changes. Check status before edits in both repos when touching both.
