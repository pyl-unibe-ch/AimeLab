# Figure 2 — Cue-selective bouton recruitment during REM sleep

Acetylcholine bidirectionally tunes emotion-encoding synapses during REM sleep — Aime et al.

## Requirements
MATLAB with Statistics and Machine Learning Toolbox and support for `exportgraphics` (R2020a or later). Both scripts use graphical file selectors; no laboratory-specific absolute paths are required.

## 1. Single-animal analysis
Run `Fig2_SingleAnimal.m` separately for each animal. Select a MAT file containing the prepared delta-F/F matrix. The script selects the first numeric 2-D matrix and transposes it if rows are fewer than columns; ensure the selected matrix is the intended frames-by-boutons array. The input must contain the conditioning segment (frames 1–2596) followed by the prepared REM segment (frame 2597 onward), sampled at 3 Hz. The conditioning timeline is hard-coded for the original protocol; this is not a raw imaging or sleep-scoring pipeline. REM frames must already be selected appropriately. Keep each animal in a separate directory because outputs use fixed filenames and may overwrite existing files.

Cue responses are means of nonnegative delta-F/F during the last three trials of each cue. Inclusion requires maximum cue response strictly above the within-animal 60th percentile; selectivity requires SI > 0.1 (CS+) or SI < -0.1 (CS−). Remaining included boutons are non-specific. Exclusion does not imply biological inactivity.

REM traces are standardized per bouton across the supplied REM segment. Three event definitions are computed. **Definition C (z >= 2.5 for at least three consecutive frames) is the manuscript criterion.** Definition B (z >= 2 for four frames) is retained in additional exploratory plots and statistics and is not the primary manuscript result. The script assumes adjacent REM samples are contiguous for event detection; if multiple bouts are concatenated, verify that boundary handling matches the original dataset preparation.

The key output is `Bouton_V16_REM_Reactivation.mat`, saved beside the input. Additional CSVs and exploratory JPEGs are also saved there.

## 2. Group analysis
Run `Fig2_GroupAnalysis.m`, select the intermediate MAT file for each animal, then cancel the file selector to proceed. Enter unique mouse IDs and choose an output directory. Use the five original animals for the manuscript analysis. The script explicitly selects Definition C and recalculates the inclusion filter. The group analysis retains the random seed (18).

The script produces class composition, per-mouse recruitment probabilities, binomial logistic mixed-effects models with mouse random intercepts, Holm-adjusted pairwise comparisons, and an adjusted model with preferred cue response standardized within mouse among selective boutons. It also retains exploratory mouse-level tests and inclusion-threshold sensitivity analyses (30–80th percentiles).

Key outputs:
- `V18c_MouseSummary.csv`, `V18c_ClassCounts.csv`, `V18c_BoutonLevel.csv`: counts and recruitment probabilities.
- `V18c_GLMM_Pairwise.csv`, `V18c_GroupStats.csv`: unadjusted models and tests.
- `V19_AdjustedGLMM.csv`: adjusted odds ratios, confidence intervals and P values.
- `V18c_ThresholdSensitivity.csv`: sensitivity analysis.
- `V18c_GroupWorkspace.mat`: group workspace.
- JPEGs: composition, three-class recruitment, additional descriptive plots, sensitivity and adjusted model predictions.

Model prediction curves are fixed-effect predictions (Conditional=false), not probabilities integrated over the random-effect distribution. Exploratory outputs are not necessarily manuscript panels.

## Reproducibility notes
The scripts require prepared input matrices and acquisition/REM-selection metadata. They do not independently detect REM episode boundaries. Check model fitting warnings before interpreting outputs.
