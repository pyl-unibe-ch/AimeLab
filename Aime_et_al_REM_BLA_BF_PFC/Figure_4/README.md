# Figure 4 — Cholinergic modulation of bouton activity during REM sleep

Aime et al. — *Acetylcholine bidirectionally tunes emotion-encoding synapses during REM sleep*.

## Requirements and execution

MATLAB R2020a or later (recommended), with Statistics and Machine Learning Toolbox. Run `Fig4_MainAnalysis.m` and select the data root. All helper functions are included in the script. 

## Input structure

```text
DataRoot/
  OPTO/
    ChAT1/Pre/normalized_DFF.mat
    ChAT1/Post/normalized_DFF.mat
    ...
  NO OPTO/
    MA010/DFF.mat
    MA010/Hypnogram.mat
    ...
```

DFF matrices are frames × boutons, with matching bouton identities and ordering in PRE and POST. Preferred MAT variable names: `dataArrayEnv`, `normalized_DFF`, `DFF`, `dff`. The loader otherwise selects the largest eligible numeric matrix. Hypnogram codes: wake = 1, NREM = 2, REM = 4. Control recordings are aligned to the hypnogram and truncated to the shorter length if necessary. The longest contiguous REM episode is split into equal first and last halves (central frame discarded for odd lengths).

## Cohorts

The analysis includes five eOPN3 animals (ChAT1, ChAT6, ChAT8, ChAT9, ChAT10; 1,075 boutons) and five controls (MA010, MA012, MA013, MA014, MA091; 1,305 boutons). All ten animals are required; missing files cause an error. ChAT6 and MA012 are used for representative plots.

## Analyses

- Mean PRE and POST activity per bouton, retaining finite pairs.
- Representative scatter plots and Spearman correlations.
- REML linear mixed-effects model: `POST ~ PRE_z*Group + (1|Mouse)`, with PRE standardized within mouse and NO_OPTO as reference.
- Mouse-level linear slopes and Spearman correlations compared using two-sided Welch tests.
- Five approximately equal-sized bins ranked by PRE activity within mouse; mean POST minus PRE per quintile.
- Paired two-sided t-tests of per-mouse median PRE and POST activity in Q1 and Q5 for eOPN3. These tests are unadjusted. No corresponding paired control tests are implemented here.
- Additional exploratory control-derived response classes and directional fractions retained from the original analysis; these are not necessarily manuscript panels.

## Outputs

`Fig4_Output/` contains PDF/PNG plots, mouse-level CSV summaries, response-class tables, Q1/Q5 PRE/POST values and a MAT workspace with the model and bouton-level data. Composite plot lettering follows the historical analysis layout rather than final manuscript panel lettering. 

The script requires preprocessed PRE/POST recordings and does not generate these from raw imaging data. No raw data are included in this package.

Contact: mattia.aime@unibe.ch — Sleep, Memory & Emotions Lab, Institute of Physiology, University of Bern, Switzerland.
