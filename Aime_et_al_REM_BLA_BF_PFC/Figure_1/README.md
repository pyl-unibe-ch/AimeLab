# Figure 1 — BLA–PFC bouton activity across sleep–wake states

Aime et al. — *Acetylcholine bidirectionally tunes emotion-encoding synapses during REM sleep*

## Running the analysis

Run `Fig1_MainAnalysis.m` in MATLAB with Statistics and Machine Learning Toolbox (e.g. for `boxplot`). Select the data root when prompted. MATLAB R2019a or later is recommended. All local analysis functions are included.

```text
Data/
  MA010/
    Hab/
      DFF.mat
      Hypnogram.mat
    FC/
      DFF.mat
      Hypnogram.mat
    Recall/
      DFF.mat
      Hypnogram.mat
  MA012/
    ...
```

DFF files contain a numeric matrix (frames × boutons; automatic transposition if needed). Preferred variable names: `dataArrayEnv`, `DFF`, `dff`, `DeltaF_F`, `DeltaFF`. Hypnogram files contain a numeric vector aligned to imaging frames (Wake=1, NREM=2, REM=4). Preferred names: `Hypnogram`, `hypnogram`, `Hypno`, `hypno`. Use exact filenames for all analysis passes. Missing Recall folders are permitted. Sampling rate: 3 Hz.

## Analysis and outputs

- Global raw DFF: mean per bouton, median across boutons, median across 500 duration-matched repetitions.
- REM-active classification: at least three consecutive frames at or above the maximum of Wake and NREM bouton-specific P95 values, as implemented in the script.
- REM-active index: REM P95 minus the maximum of Wake and NREM P95.
- Additional within-state event metrics: z ≥ 2.5 for at least three consecutive frames.
- Mouse-level inference; bouton-level ECDFs are descriptive.
- Random seed: 18 (Twister). Keep the original mouse folder names/order, session availability and resampling sequence for exact reproduction.

Outputs are saved under `Fig1_Output_v13`: CSV summary and replicate tables, PNG and MATLAB FIG plots, analysis parameters, global-activity pairwise statistics (Greenhouse–Geisser RM ANOVA and Holm–Sidak-adjusted paired t-tests), and Prism-ready mouse-level tables. 

## Scope and validation

The main script includes an auxiliary paired median-versus-P90 comparison. Separate tests against zero are provided by the companion script below. No experimental data are included.

Contact: mattia.aime@unibe.ch — Sleep, Memory & Emotions Lab, Institute of Physiology, University of Bern, Switzerland.

## Companion scripts

- `Fig1G_REM_Active_vs_Suppressed.m`: post-FC class-specific activity and mouse-level RM ANOVA with Greenhouse–Geisser correction and Holm–Sidak paired comparisons. Classification uses >= threshold for three consecutive frames. Exports Prism tables, statistics and figures.
- `Fig1K_REM_ActiveIndex.m`: standalone post-FC resampling and one-sample tests against zero. Reports two-sided and directional raw P values, but Holm–Sidak adjustment is applied to directional tests only.  Independent RNG sequences can produce different matched samples despite the same seed.


Representative heatmap plotting scripts are not included in this package. 
