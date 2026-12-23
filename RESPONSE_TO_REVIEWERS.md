# Response To Reviewers

We thank the reviewers for their careful reading and constructive suggestions. The revision has two main goals: first, to make the mechanistic interpretation more cautious, because the experiments do not directly demonstrate passive head-neck mechanics; and second, to add reproducible quantitative analyses so that the main claims no longer rely on visual inspection of traces alone.

All new analyses use existing processed data only. No new animal experiments or new animal-derived measurements were added. New computational outputs are generated with:

```sh
uv run headroll analysis
```

This writes the following tables to `plots/analysis/`:

- `dataset_metadata.csv`
- `fixed_sine_frequency_response.csv`
- `tracking_error.csv`
- `intact_vs_haltereless_stats.csv`
- `stimulus_fidelity.csv`
- `model_fit_summary.csv`
- `model_sensitivity.csv`

Relevant code changes are in `src/headroll/revision_analysis.py`, `src/headroll/model_fit.py`, and `src/headroll/cli.py`. The added tests are in `tests/test_revision_analysis.py` and `tests/test_model_fit.py`.

Current verification:

- `uv run pytest` passes.
- `uv run headroll analysis` writes all seven CSV tables.
- `git diff --check` passes in both the analysis and manuscript repositories.
- We could not compile the manuscript in this environment because `latexmk`, `tectonic`, and `pdflatex` are not installed.

## Reviewer 1

### Summary Comment

**Reviewer comment:** The paper is interesting and well presented, and suggests that hoverflies may stabilize gaze during high-frequency disturbances by exploiting physical properties of the head-neck joint.

**Response:** We thank the reviewer for this positive assessment. We have revised the manuscript to preserve this main interpretation while making it explicit that the passive mechanism is a plausible explanation supported by behavior and simulations, not a mechanism directly demonstrated by mechanical measurements. This change appears in the title, abstract, significance statement, results, model section, discussion, and limitations.

**Where changed:**

- `headroll-manuscript/sub/section/titlepage.tex`: cautious title.
- `headroll-manuscript/sub/section/abstract.tex`: active/passive wording and direct-test caveat.
- `headroll-manuscript/sub/section/sigstatement.tex`: "suggest" / "could help explain" wording.
- `headroll-manuscript/main.tex`: model/results/discussion language softened.
- `headroll-manuscript/main.tex`: limitations now explicitly state that direct passive-mechanics measurements were not performed.

### Major Comment 1: Mechanism Not Directly Demonstrated

**Reviewer comment:** The paper does not itself show that the passive mechanism works in hoverflies. The title and discussion need to reflect that this is a possible explanation rather than a demonstrated mechanism.

**Status:** Addressed.

**Response:** We agree. We changed the title from a stronger passive-mechanism claim to "High-speed gaze stabilization in hoverflies can be explained by passive head-neck mechanics." We also revised the abstract, significance statement, model section, discussion, and limitations so that simulations are presented as support for plausibility rather than proof. We added explicit limitations stating that anesthetized/manual displacement tests, step responses, and direct estimates of head-neck stiffness and damping would be needed to demonstrate the biological mechanism.

**Where changed:**

- `sub/section/titlepage.tex`: title now says "can be explained by passive head-neck mechanics."
- `sub/section/abstract.tex`: states that the behavior "could be explained" by active and passive mechanisms and predicts future mechanical measurements.
- `sub/section/sigstatement.tex`: says experiments and simulations "suggest" passive head-neck mechanics could help explain the behavior.
- `main.tex`: discussion now calls the interpretation a mechanistic hypothesis rather than a direct demonstration.
- `main.tex`: limitations now explicitly list the direct passive-mechanics experiments that were not performed.
- `methods.tex`: animal preparation now states that no anesthetized/sacrificed animals or manual-displacement/step-response tests were performed.

### Major Comment 2: Lack Of Statistical Analysis

**Reviewer comment:** There is largely a lack of statistical analysis throughout. The manuscript should not rely on visual inspection of figures alone.

**Status:** Addressed in the analysis workflow and manuscript text; figure-level incorporation remains partial.

**Response:** We added a reproducible revision-analysis workflow that writes quantitative CSV tables from the existing processed `.mat` files. These include per-fly fixed-sine frequency responses, conventional nonnegative gain magnitude, phase, complex response values, tracking error, intact-vs-haltereless tests, confidence intervals, effect sizes, p-value correction, dataset metadata, and stimulus fidelity summaries. The manuscript methods now describe these analyses, and Figure 3/Bode captions direct readers to the revised analysis tables.

We have not yet redrawn all manuscript figures to include every new table-derived metric as visible panels. At present, the new quantitative results are exported as reproducible tables under `plots/analysis/`; adding supplementary figure panels would be a natural next revision step if requested.

**Where changed:**

- `src/headroll/revision_analysis.py`: `run_revision_analysis()` writes the main revision tables.
- `src/headroll/model_fit.py`: passive-model fitting and sensitivity tables.
- `src/headroll/cli.py`: adds `headroll analysis`.
- `tests/test_revision_analysis.py` and `tests/test_model_fit.py`: regression tests for the new outputs.
- `methods.tex`: new "Statistical analysis" subsection.
- `sub/figs/bode.tex`: caption now references revised tables with thorax-relative responses, tracking error, sample sizes, and statistical comparisons.

### Detailed Comment: Title

**Reviewer comment:** The title should reflect that the mechanism has not been demonstrated, e.g. "can be explained by passive inertial damping."

**Status:** Addressed.

**Response:** We adopted the suggested cautious structure but replaced "inertial damping" with the more physically precise "passive head-neck mechanics," consistent with Reviewer 2's terminology concern.

**Where changed:**

- `sub/section/titlepage.tex`.

### Detailed Comment: Introduction Framing

**Reviewer comment:** The introduction sets up a comparative hypothesis across fly species, while the later manuscript focuses on the hoverfly. Consider tweaking the introduction to focus on the hoverfly while treating the other species as comparisons.

**Status:** Partially addressed.

**Response:** We retained the comparative framing because the blowfly and horsefly data remain central to showing that the high-frequency response is unusual in hoverflies. We did, however, keep the hoverfly-specific motivation explicit in the introduction and abstract, and the results now more clearly transition from cross-family comparison to hoverfly-focused mechanism.

**Where changed:**

- `main.tex`: introduction frames the comparison across blowflies, horseflies, and hoverflies, then states that the study initially compared the three families and searched for species-specific adaptations.
- `sub/section/abstract.tex`: final sentences now focus on hoverfly active/passive mechanisms while retaining the comparative context.

### Detailed Comment: Low Sample Sizes, Especially E. tenax And T. bromius

**Reviewer comment:** The sample size is low in some experiments, especially `E. tenax`; add more data or remove/demote this species. `T. bromius` would also benefit from more flies.

**Status:** Addressed by demotion/qualification; no new animals added.

**Response:** We did not collect new animals as part of this revision. Instead, we changed the manuscript to treat `E. tenax` as an illustrative single-animal observation, not species-level inferential evidence. The dataset metadata table also flags `E. tenax` as `illustrative_n1`. We retained `T. bromius` because it is one of the core comparison species, but the revised analysis tables report sample sizes per frequency and condition so that the statistical strength is explicit.

**Why no new data:** The revision scope uses existing processed data only. New animal experiments are outside the current revision scope and would require new data collection and analysis.

**Where changed:**

- `main.tex`: `E. tenax` is described as illustrative rather than inferential.
- `sub/figs/otherspecies.tex`: caption states that the `E. tenax` recording is illustrative only.
- `plots/analysis/dataset_metadata.csv`: includes `illustrative_n1` flag.
- `src/headroll/revision_analysis.py`: dataset metadata generation.

### Detailed Comment: "Chirp Stimulus" Terminology

**Reviewer comment:** Clarify "chirp stimulus" for readers unfamiliar with the term, or avoid it.

**Status:** Addressed.

**Response:** We now define the chirp as a sinusoidal stimulus whose frequency varies over time, both in the Results and Methods. The caption also says the stimulus has a time-varying frequency profile.

**Where changed:**

- `main.tex`: Results define the stimulus as increasing from 0 to 20 Hz in 5 s and decreasing back to 0 Hz in 5 s.
- `methods.tex`: stimulus protocol gives the chirp equation and defines the chirp rate.
- `sub/figs/chirp.tex`: caption describes a time-varying frequency profile.

### Detailed Comment: "Considerably Longer Than For The Others"

**Reviewer comment:** This is true for intact flies but not horseflies with halteres removed; specify intact flies.

**Status:** Addressed.

**Response:** We revised the sentence to specify intact animals.

**Where changed:**

- `main.tex`: the phase-lag comparison now begins "For intact animals..."

### Detailed Comment: Reference For Measurements

**Reviewer comment:** Add a reference for where measurements are taken from.

**Status:** Partially addressed.

**Response:** We clarified the source and interpretation of model parameters in the Head-neck model methods. The original model is tied to Sabatier et al. 2014, and the revised analysis now also fits stiffness and damping to existing hoverfly responses as a plausibility analysis. However, we do not claim that the fitted values are direct biological measurements. We explicitly state that direct mechanical measurements were not performed.

**Where changed:**

- `methods.tex`: Head-neck model subsection cites the prior blowfly model and describes parameter choices.
- `methods.tex`: model-fitting paragraph explains the fitted revision-analysis parameters and their limitations.
- `plots/analysis/model_fit_summary.csv`: reports fitted stiffness/damping and uncertainty.

### Detailed Comment: Figure 7 "Yellow Trace"

**Reviewer comment:** The Figure 7 legend says "yellow trace"; the trace appears green.

**Status:** Addressed.

**Response:** We changed "yellow trace" to "green trace."

**Where changed:**

- `sub/figs/model.tex`.

### Detailed Comment: Figure 7 "Replot"

**Reviewer comment:** "replot" should be "replotted."

**Status:** Addressed.

**Where changed:**

- `sub/figs/model.tex`.

### Detailed Comment: Haltere Removal Has Low-Frequency But Not High-Frequency Effects

**Reviewer comment:** Please speculate on why haltere input affects lower-frequency oscillations but not high-frequency oscillations. Could the hoverfly switch strategies once the motion-blur limit is reached?

**Status:** Addressed cautiously.

**Response:** We revised the Discussion to frame hoverfly stabilization as potentially combining active and passive mechanisms with complementary dynamic ranges. We explain that at lower frequencies, halteres can contribute to fast active compensatory head movements, while at higher rotational accelerations a passive mechanical contribution could be beneficial because it avoids sensory/transduction and motor delays. We avoided overclaiming a proven switch because the mechanism has not been directly measured.

**Where changed:**

- `main.tex`: "Active and passive mechanisms for gaze stabilization" subsection.
- `main.tex`: "Passive head-neck mechanics in the context of hoverfly flight behavior" subsection.

### Detailed Comment: "Hybrid System That Hoverflies Have Developed"

**Reviewer comment:** Pending demonstration of the physics of the neck joint, use more cautious wording such as "appear to have developed."

**Status:** Addressed.

**Response:** We removed/softened "hybrid system" language and now describe "active and passive mechanisms" that hoverflies "appear to combine." This also addresses Reviewer 2's concern that "hybrid" has a specific engineering meaning.

**Where changed:**

- `main.tex`: discussion subsection retitled "Active and passive mechanisms for gaze stabilization."
- `sub/section/abstract.tex` and `sub/section/sigstatement.tex`: "hybrid control system" replaced by active/passive language.

### Detailed Comment: Minimum Frame Rate

**Reviewer comment:** The methods say "up to 1200 fps"; what was the minimum frame rate?

**Status:** Addressed.

**Response:** We now report frame-rate ranges reconstructed from processed metadata: fixed-frequency experiments were 50-1200 fps for `C. vicina`, 100-1000 fps for `T. bromius`, and 100-1200 fps for `E. aeneus`. Chirp experiments were 800 fps for `C. vicina`, `T. bromius`, `E. balteatus`, and `E. tenax`, and 1200 fps for `E. aeneus`. Model outputs are also reported.

**Where changed:**

- `methods.tex`: Experimental setup.
- `plots/analysis/dataset_metadata.csv`: frame-rate summaries.

### Detailed Comment: Exclusion Counts

**Reviewer comment:** How many animals/videos were excluded, and what proportion of all animals/videos does this represent?

**Status:** Partially addressed; raw exclusion counts cannot be reconstructed.

**Response:** We agree that exclusion counts would be useful. The processed `.mat` files preserve the trials included in analysis but not the full set of attempted animals/videos or raw exclusion decisions. Therefore, we cannot reconstruct the number or proportion excluded from the processed data alone. We added this limitation to the Methods and added dataset metadata tables summarizing reconstructable fly counts, trial counts, frequency counts, and frame-rate ranges.

**Why not fully addressed:** The raw acquisition/exclusion logs are not present in the processed dataset available for this revision.

**Where changed:**

- `methods.tex`: Video analysis.
- `plots/analysis/dataset_metadata.csv`.

## Reviewer 2

### Summary Comment

**Reviewer comment:** The study is interesting and relevant, but the passive mechanism appears not to be directly tested and alternative sensory-feedback explanations remain possible.

**Response:** We thank the reviewer for clearly articulating this issue. The revised manuscript now treats passive mechanics as a plausible explanation rather than a demonstrated mechanism. We also explicitly discuss alternative explanations, including ultra-low-latency sensory feedback and specialized neck proprioception, in the limitations.

**Where changed:**

- `sub/section/titlepage.tex`, `sub/section/abstract.tex`, `sub/section/sigstatement.tex`: cautious framing.
- `main.tex`: discussion and limitations.
- `methods.tex`: explicitly states that direct passive-mechanics tests were not performed.

### Major Comment: Alternative Hypotheses And Sensory Feedback

**Reviewer comment:** The passive hypothesis is not directly tested against alternatives such as specialized neck proprioception, ultra-low-delay sensory feedback, or fast muscles. The study cannot fully reject these alternatives.

**Status:** Addressed by reframing and limitations; not fully resolved experimentally.

**Response:** We agree. We do not claim that the current data reject these alternatives. We revised the title, abstract, significance statement, results, and discussion to state that passive head-neck mechanics can explain the observations but are not directly demonstrated. We also added explicit limitations saying that direct mechanical tests would be needed to distinguish passive mechanics from ultra-low-latency sensory feedback or specialized proprioceptive mechanisms.

**Why not fully resolved:** Rejecting these alternatives would require new experimental manipulations or direct mechanical measurements, which were not collected for this revision.

**Where changed:**

- `main.tex`: opening Discussion paragraph.
- `main.tex`: Limitations of the study.
- `methods.tex`: Animal preparation and Head-neck model sections.

### Major Comment: Direct Measurement Of Passive Mechanics

**Reviewer comment:** The authors should directly measure passive mechanics, e.g. anesthetized hoverflies, imposed motor experiments, or manual head-displacement release tests, as in Cellini et al. 2021.

**Status:** Not experimentally addressed; acknowledged as required future work.

**Response:** We agree that these experiments would provide the strongest evidence. We did not add new anesthetized/manual displacement experiments in this revision. Instead, we now state explicitly that no anesthetized/sacrificed animals, manual-displacement tests, or step-response measurements were performed, and that such experiments would be needed to demonstrate the passive mechanism and estimate biological stiffness/damping directly.

**Why not done:** This revision uses existing processed experimental data and new computational analyses only. New animal experiments are outside the current scope.

**Where changed:**

- `methods.tex`: Animal collection/preparation states that direct passive-mechanics measurements were not performed.
- `main.tex`: Limitations lists anesthetized/immobilized preparations, imposed thorax rotations, manual head-displacement release tests, step responses, and direct stiffness/damping estimates as needed future work.

**Still to do:** The current manuscript cites Cellini and Mongeau 2020 for related active-vision/gaze-stabilization context, but it has not yet added the specific Cellini et al. Current Biology 2021 citation requested by the reviewer. That citation should be added before submission if we want the response to say this point is fully addressed in the Discussion.

### Major Comment: Model Parameters Should Be Fit

**Reviewer comment:** Stiffness and damping appear manually chosen. Fit these parameters to the experimental data.

**Status:** Addressed computationally.

**Response:** We added a model-fitting workflow that fits passive-model torsional stiffness and damping to existing high-frequency intact `E. aeneus` fixed-sine responses. The output table reports fitted parameters, objective value, baseline objective, bootstrap uncertainty, and interpretation. A sensitivity sweep around the optimum is also written. The methods now describe the fit and caution that fitted parameters are model-consistent values, not direct biological measurements.

**Where changed:**

- `src/headroll/model_fit.py`: fitting, bootstrap, sensitivity sweep.
- `plots/analysis/model_fit_summary.csv`.
- `plots/analysis/model_sensitivity.csv`.
- `methods.tex`: Head-neck model subsection.

**Note:** The bootstrap interval for stiffness reaches the search lower bound in the current output, so the manuscript should interpret stiffness as weakly identified by high-frequency data alone.

### Major Comment: Metrics For Evaluating Stabilization Performance

**Reviewer comment:** Figure 3 uses the global/camera coordinate frame, which obscures head control relative to the thorax. Provide thorax-relative metrics and tracking error following Windsor and Taylor 2017.

**Status:** Addressed in tables and Methods; figure-level incorporation remains partial.

**Response:** We added conventional complex-response tables that include thorax-relative stabilization response and derived camera-frame head response. We also added tracking error using the formula `sqrt(1 + gain^2 - 2*gain*cos(phase_rad))`, so performance reflects both gain magnitude and phase. The Methods and Bode caption now point readers to these revised analyses.

**Where changed:**

- `src/headroll/revision_analysis.py`: `fixed_sine_frequency_response()` and `tracking_error_table()`.
- `plots/analysis/fixed_sine_frequency_response.csv`.
- `plots/analysis/tracking_error.csv`.
- `methods.tex`: Statistical analysis subsection.
- `sub/figs/bode.tex`: caption notes thorax-relative responses and tracking error in revision tables.

**Still to do:** The existing Bode figure image itself has not yet been redrawn with thorax-relative panels or tracking-error panels. The reproducible table output exists and can be used to build supplementary panels in a subsequent figure update.

### Major Comment: Comparative Hoverfly Data And E. tenax n=1

**Reviewer comment:** Figure 6 only shows chirp data, so cross-species comparison is qualitative. `E. tenax` is n=1 and should be treated as preliminary. Head wobble claims are qualitative and should be quantified or removed/demoted.

**Status:** Addressed by qualification/demotion; no new cross-species fixed-sine data added.

**Response:** We agree. We now explicitly treat `E. tenax` as illustrative only. We also demoted the cross-hoverfly comparison to qualitative observations consistent with, but not proving, a shared mechanism. Head wobble is now described as qualitative video observation and hypothesis-generating evidence, not as a quantified result.

**Why not fully addressed with new quantification:** Fixed-sine gain/phase datasets are not available for `E. tenax` and `E. balteatus` in the processed data, and no new animal experiments were collected. Quantifying head wobble across species would require additional annotation or analysis of videos beyond the current processed tables.

**Where changed:**

- `main.tex`: hoverfly cross-species section.
- `sub/figs/otherspecies.tex`: `E. tenax` caption states n=1 is illustrative only.
- `plots/analysis/dataset_metadata.csv`: `E. tenax` flagged as `illustrative_n1`.

### Minor Comment: Line 37, "Body Roll"

**Reviewer comment:** "body roll."

**Status:** Addressed/reviewed.

**Response:** We reviewed the early manuscript wording and now use "body-roll" or "roll oscillations of the body/thorax" where appropriate. The abstract also specifies "fast roll oscillations of the body."

**Where changed:**

- `sub/section/abstract.tex`.
- `main.tex`: Introduction and Results wording.

### Minor Comment: Line 43, Incomplete Sentence

**Reviewer comment:** Incomplete sentence.

**Status:** Addressed/reviewed.

**Response:** We reviewed the opening section and no incomplete sentence remains in the revised Introduction/Abstract text. The early Introduction now proceeds directly from sensory feedback delays and head mechanics into the figure and comparative framing.

**Where changed:**

- `main.tex`: Introduction.
- `sub/section/abstract.tex`.

### Minor Comment: Stimulus FFT And Equal Magnitude Across Frequencies

**Reviewer comment:** Provide an FFT to ensure the motors generated equal magnitude displacement across frequencies. Add another x-axis on Fig. 1B-D showing frequency.

**Status:** Partially addressed.

**Response:** We added a stimulus-fidelity analysis table summarizing measured stimulus amplitude and FFT peak frequency/error from existing stimulus traces. This provides a quantitative check of stimulus frequency and amplitude fidelity from the processed data.

**Where changed:**

- `src/headroll/revision_analysis.py`: `stimulus_fidelity()`.
- `plots/analysis/stimulus_fidelity.csv`.

**Still to do:** We have not yet redrawn Figure 1 with an added frequency x-axis. That remains a figure-generation task if the revised figure set is updated.

### Minor Comment: Negative Gain Values

**Reviewer comment:** Gain should not be negative and should be unitless, not arbitrary units.

**Status:** Addressed in analysis tables and captions; figure image regeneration remains pending.

**Response:** We now convert existing signed gain/phase values to conventional complex responses and report nonnegative gain magnitude with phase carrying response direction. The Bode caption now says "nonnegative gain magnitude." The table includes complex real/imag values for reproducibility. Because input and output are both angles, gain is unitless.

**Where changed:**

- `src/headroll/revision_analysis.py`: `fixed_sine_frequency_response()`.
- `plots/analysis/fixed_sine_frequency_response.csv`.
- `sub/figs/bode.tex`: "Average nonnegative gain magnitude."
- `main.tex`: Results text now describes response magnitude and phase rather than negative gain as gain.

**Still to do:** The static Bode image files have not yet been regenerated to reflect nonnegative gain magnitude. The underlying CSV analysis is available.

### Minor Comment: Replace "Inertial Damping"

**Reviewer comment:** "Inertial damping" is imprecise; replace with "passive mechanics."

**Status:** Addressed.

**Response:** We replaced the phrase throughout active manuscript text with "passive head-neck mechanics," "passive mechanics," or a specific description of inertia, stiffness, and damping. A grep of manuscript `.tex` files shows no remaining active instances of "inertial damping."

**Where changed:**

- `sub/section/titlepage.tex`.
- `sub/section/abstract.tex`.
- `sub/section/sigstatement.tex`.
- `main.tex`.
- `sub/figs/model.tex`.

### Minor Comment: Fig. 1B-D Should Show Standard Deviation, Not Standard Error

**Reviewer comment:** Show STD. STE is not justified since there is no statistical comparison between groups.

**Status:** Addressed in captions/prose; image regeneration remains pending if shading source needs to change.

**Response:** We revised the chirp and distribution captions so descriptive shading is described as mean +/- standard deviation rather than standard error.

**Where changed:**

- `sub/figs/chirp.tex`.
- `sub/figs/slipspeed.tex`.
- `sub/figs/slipspeedmode.tex`.
- `sub/figs/bode.tex`.

**Still to verify:** If the plotted image files themselves still display standard-error shading from the old plotting pipeline, the plotting code/figure images should be regenerated or the caption should be matched to the actual plotted quantity before submission.

### Minor Comment: Replace "Hybrid Control System"

**Reviewer comment:** "Hybrid" has a specific control-theory meaning; use active and passive mechanisms.

**Status:** Addressed.

**Response:** We removed/softened "hybrid control system" language and replaced it with "active and passive mechanisms."

**Where changed:**

- `sub/section/abstract.tex`.
- `sub/section/sigstatement.tex`.
- `main.tex`: Discussion subsection title and text.

### Minor Comment: Tense Changes

**Reviewer comment:** Paragraph starting on line 92 changes tense; make consistent.

**Status:** Addressed/reviewed.

**Response:** We reviewed and revised Results wording for consistency. The current Results uses past tense for experiments and observations, with present tense reserved for general interpretation.

**Where changed:**

- `main.tex`: Results section.

### Minor Comment: Neck Motor Disengagement / Switching

**Reviewer comment:** How might the neck motor system be disengaged? Is switching sensory-feedback driven?

**Status:** Partially addressed.

**Response:** We revised the Discussion to make this a hypothesis, not a conclusion. The manuscript now discusses the need for an ability to switch between passive/free-spinning and active neck-control modes, notes that this could act through muscle physiology or mechanical coupling, and compares the idea to the odonate head-arrester system. We do not claim to know whether the switch is sensory driven.

**Why not fully resolved:** Determining the switching mechanism would require anatomical, mechanical, or in vivo imaging experiments that were not performed here.

**Where changed:**

- `main.tex`: Anatomical specializations of the head-neck joint.
- `main.tex`: Limitations.

### Minor Comment: Engage With Cellini Et Al. 2021

**Reviewer comment:** Discuss Cellini et al. 2021, which directly measured passive mechanics of the head-neck joint in a Dipteran fly, including yaw damping and stiffness contributions to saccades.

**Status:** Not yet fully addressed.

**Response:** The revised manuscript now discusses the need for direct mechanical measurements and cites related Cellini/Mongeau work already present in the bibliography, but it has not yet added the specific Cellini et al. 2021 Current Biology paper requested by the reviewer or compared its yaw/head-neck findings to the hoverfly roll-axis hypothesis.

**Why not done yet:** This requires adding the correct bibliography entry and writing a focused Discussion paragraph comparing axes, species, and experimental preparations. It is a clear remaining manuscript task before submission.

**Suggested addition:** Add the Cellini et al. 2021 Current Biology reference and a short Discussion paragraph noting that direct measurements in other dipterans found passive neck mechanics can contribute to head dynamics, while the present study infers plausibility in hoverflies from behavior and simulation rather than measuring stiffness/damping directly. The paragraph should also note that head-neck mechanics may be anisotropic across yaw, pitch, and roll, so hoverfly roll-axis mechanics should not be assumed from other species/axes.

## Remaining Items Before Submission

The revision now addresses the central reviewer concerns at the level of manuscript framing and reproducible analysis tables. The main remaining tasks are figure/manuscript polish items rather than new animal data:

- Add the specific Cellini et al. 2021 Current Biology citation and a comparison paragraph in the Discussion.
- Decide whether to redraw Figure 1 with a frequency x-axis.
- Decide whether to regenerate Bode figures with nonnegative gain magnitude and add supplementary panels for thorax-relative response and tracking error.
- Ensure any captions claiming standard deviation match the actual shaded quantity in the plotted figure files.
- Compile the manuscript in a TeX-enabled environment and fix any LaTeX issues.
