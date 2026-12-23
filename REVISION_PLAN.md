# Revision Implementation Plan

## Summary

Address the reviewer requests in `REVIEWS.md` by adding reproducible analyses, new computational simulations, and targeted manuscript revisions. No new animal experiments or new animal-derived measurements will be collected.

The work spans two sibling folders:

- Analysis/code/data repo: `/Users/benh/github/headroll`
- Manuscript repo: `/Users/benh/github/headroll-manuscript`

## Data And Simulation Scope

- Use existing animal experimental data only; no new animal experiments or new animal-derived measurements.
- New computational work is in scope, including reanalysis of existing processed `.mat` files, new simulations, model fitting, bootstrap uncertainty estimates, parameter-sensitivity sweeps, and comparison against simple alternative models.
- Treat simulations as support for plausibility and model transparency, not as direct proof that the passive head-neck mechanism operates biologically.

## Analysis Changes

- Add a revision-analysis workflow to the `headroll` package that writes outputs under `plots/analysis/`.
- Recompute fixed-sine frequency responses from existing traces to produce conventional nonnegative gain magnitude, phase, and complex response values.
- Add thorax-relative head-control metrics using the head response relative to the driven thorax/stimulus.
- Add tracking-error metrics following Windsor and Taylor 2017 so stabilization performance reflects both gain and phase.
- Add intact-vs-haltereless statistical summaries with per-fly values, corrected p-values, confidence intervals, and effect sizes.
- Quantify stimulus fidelity from existing stimulus traces, including frequency-domain summaries where feasible.
- Add dataset metadata tables for fly counts, trial counts, frame-rate ranges, and any exclusion/quality metadata reconstructable from the processed data.
- Fit the passive head-neck model to existing hoverfly fixed-sine responses and report fitted stiffness/damping with uncertainty and sensitivity sweeps.
- Optionally add a simple active-feedback/latency model comparison to address sensory-feedback alternatives without overclaiming mechanism.

## Manuscript Changes

- Update the title in `/Users/benh/github/headroll-manuscript/sub/section/titlepage.tex` to be cautious, for example: "High-speed gaze stabilization in hoverflies can be explained by passive head-neck mechanics."
- Revise the abstract and significance statement to avoid claiming that the passive mechanism is directly demonstrated.
- Replace imprecise "inertial damping" wording with "passive head-neck mechanics" or a specific mechanical description.
- Replace "hybrid control system" with "active and passive mechanisms" unless discussing engineering hybrid systems explicitly.
- Update Results text around the Bode analysis to report conventional gain, phase, thorax-relative metrics, tracking error, and new statistics.
- Treat `E. tenax` as an illustrative `n=1` observation, not inferential evidence.
- Remove or demote qualitative "head wobble" claims unless they can be quantified from existing data or videos.
- Strengthen limitations to state that direct passive-mechanics measurements, such as anesthetized step responses, were not performed and would be needed to prove the mechanism.

## Figures, Captions, And Methods

- Update Bode captions to describe nonnegative gain magnitude, phase, tracking error, coordinate frame, sample sizes, and statistical tests.
- Update chirp and distribution captions to use standard deviation where shading is descriptive rather than inferential.
- Fix minor caption issues such as "yellow trace" if the trace is green and "replot" to "replotted."
- Add or revise supplementary panels for thorax-relative Bode metrics, tracking error, stimulus FFT/fidelity, and model-fit sensitivity.
- Add a statistical analysis subsection to `methods.tex`.
- Add model-fitting and simulation details to the Head-neck model methods.
- Report exact frame-rate ranges from processed metadata and clarify what exclusion counts can or cannot be reconstructed.

## Tests And Validation

- Keep the existing test suite passing with `uv run pytest`.
- Add tests showing reconstructed gain/phase match existing MATLAB-derived `DATA_*_gain_phase.mat` values within tolerance.
- Add tests for nonnegative gain magnitude, phase handling, tracking-error edge cases, missing data, and reproducible bootstrap outputs.
- Validate generated analysis tables for expected columns, finite values where data exist, and explicit `n=1` handling for `E. tenax`.

## Assumptions

- The manuscript repository is a separate sibling git repo initialized at `/Users/benh/github/headroll-manuscript`.
- Existing processed `.mat` files are sufficient for reanalysis, simulations, and summary metadata, but raw exclusion counts may not be recoverable.
- Any claims requiring direct passive-mechanics measurements will be framed as limitations or future work, not as completed evidence.
