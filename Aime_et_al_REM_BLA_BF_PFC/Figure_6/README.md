# Figure 6 — Pharmacological modulation of BLA–PFC boutons during REM sleep

Acetylcholine bidirectionally tunes emotion-encoding synapses during REM sleep — Aime et al.

Sleep, Memory & Emotions Lab, Institute of Physiology, University of Bern, Switzerland.

## Requirements

MATLAB R2020a or later (exportgraphics), Statistics and Machine Learning Toolbox, and the processed single-animal pharmacology MAT files. Raw imaging preprocessing and trigger identification are not performed by these scripts.

## Input data

Use one processed file per mouse and drug session. For the within-drug analysis, filenames must end in `_BLA_PharmAnalysis_Local20s.mat`. The direct comparison accepts `*_BLA_PharmAnalysis_*.mat` (or `*_BLA_PharmAnalysis.mat` if no files match the first pattern). Each file contains a `Results` structure.

Required fields for the group analysis include `mouseID`, `drug`, `fps`, `DFF` (frames × boutons), `hypnogram`, `nFrames`, `nBoutons`, `trigger.frame`, `REM.startFrame`, `REM.endFrame`, and `BoutonMetrics` (one row per bouton). Optional three-state metrics and `controlStates.nextWake` support additional visualizations. The comparison script requires `mouseID`, `drug`, and a `BoutonMetrics` table with `MeanDFF_PRE_Matched`, `MeanDFF_POST_Matched`, and `DeltaDFF_Matched`.

## Analysis workflow

1. Run `Fig6_GroupAnalysis.m` separately for each drug, selecting all corresponding single-animal files from one folder. The script recomputes mean PRE and POST activity from equal-duration windows immediately around the drug trigger, within the same REM episode. Each window is at most 20 s and both are shortened equally when necessary. POST includes the trigger frame. Mouse-level paired tests use median bouton activity per mouse; direction fractions are calculated from finite paired bouton values. Pooled bouton analyses are descriptive.
2. Run `Fig6_DrugComparison.m` and select a folder containing one processed file per mouse and drug. Mouse-level comparisons are paired by mouse identifier, not by bouton identity. The script compares median within-bouton POST-minus-PRE changes and percentages of increased boutons, and fits hierarchical models. Boutons from different drug sessions are treated as distinct units.

**Input consistency:** The direct comparison reads the matched metrics already stored in the single-animal files; it does not recompute the windows. The group analysis does not overwrite those files. Ensure that the stored metrics use the same matched-window definition before comparing drugs. Use only the intended experimental cohort and avoid duplicate mouse–drug files. The group analysis also uses stored metrics for heatmap sorting.

## Outputs

Both scripts save numerical summaries, source-data workbooks, MATLAB results and figure files in the selected input folder. The group analysis exports mouse summaries, bouton tables, response fractions and matched-window metadata. The direct comparison exports paired mouse-level summaries, statistics and bouton-level source data. Additional plots and statistical summaries are included for characterization of the data.

## Adaptation to other datasets

Animal identifiers are read from the input files. Other datasets can be analyzed using the same structure and consistent matched-window metrics. Select the appropriate cohort and drug sessions to reproduce the published analysis.
