# Band-specific HNR in repeated sustained vowels of patients with laryngeal lesions

The pipeline computes harmonics-to-noise ratio (HNR) in
formant-defined frequency bands for each production of a sustained /a/, and tests with linear
mixed-effects models whether the change across repeated productions differs between benign
lesions, dysplasia and laryngeal squamous cell carcinoma.

**The recordings and clinical data are not included in this repository**

## Repository structure
```
matlab/
  config_glos.m              all paths and parameters
  run_01_load.m              load segments + quality checks
  run_02_diagnoses.m         load diagnoses, match them to recordings
  run_03_features.m          band HNR features
  features/                  extract_segment_hnr, band_hnr_window, harmonic_fit, refine_f0
  io/                        loading of input data and summaries
python/
  extract_praat.py           F0 and formant tracks (Praat)
  extract_voice_praat.py     jitter, shimmer, CPPS (Praat)
  fig_trajectories.py        figure: HNR across productions
R/
  run_lme.R                  linear mixed-effects models
supplementary/               Supplementary Material of the paper (PDF)
```

## Run order
From the repository root:

| Step | Command | Output |
|---|---|---|
| 1 | `matlab/run_01_load.m` | `data/interim/segments_raw.mat` |
| 2 | `matlab/run_02_diagnoses.m` | `data/interim/patients.csv` |
| 3 | `python python/extract_praat.py` | `data/interim/f0_praat.csv`, `formants_praat.csv` |
| 4 | `matlab/run_03_features.m` | `data/features/hnr_segments.csv` |
| 5 | `python python/extract_voice_praat.py` | `data/features/praat_voice.csv` |
| 6 | `Rscript R/run_lme.R` | `results/lme_hnr/`, `results/lme_standard/` (model outputs, diagnostic plots) |
| 7 | `python python/fig_trajectories.py` | `results/figures/fig_trajectories.pdf` |


## Statistical model
For each feature: `feature ~ diagnosis * repetition + sex + (1 | patient)` (lme4/lmerTest, REML,
Satterthwaite df; EMMs and contrasts with emmeans). Benjamini-Hochberg FDR correction is applied
separately for each contrast across the features of a set (18 HNR-based features, 8 standard measures).

## Supplementary Material
`supplementary/JoV_Supplement.pdf` - tests of the fixed effects, pairwise between-group contrasts of
changes for all features, and model diagnostic plots. The tables are produced by `R/run_lme.R`
(`results/lme_hnr/lme_results.xlsx`, `results/lme_standard/lme_results.xlsx`), the diagnostic plots by
`R/run_lme.R` and Figure 1 of the paper by `python/fig_trajectories.py`.

## Input data
Put the data in `input_data/`
```
input_data/
  audio/          one WAV file per production of /a/ (mono or stereo, in our case 22 050 Hz)
  manifest.csv    one row per production
  clinical.csv    one row per patient
```
`manifest.csv`

| column | description |
|---|---|
| `patient_id` | patient identifier, `P` + number, e.g. `P07` |
| `segment_index` | production number (1, 2, 3) |
| `file` | WAV file name in `input_data/audio/` |
| `duration_s` | duration in seconds (consistency check) |
| `fs` | sampling rate in Hz |

`clinical.csv`

| column | description |
|---|---|
| `patient_id` | as in `manifest.csv` |
| `diagnosis` | `Benign`, `Dysplasia` or `Cancer` (histopathology); empty = patient excluded |
| `exclusion_reason` | reason for exclusion (empty if included) |
| `age` | years |
| `sex` | `M` or `F` |
| `dysplasia_grade` | `LSIL`, `MSIL` or `HSIL` (dysplasia only; may be empty) |

## Requirements
- MATLAB R2021a or newer with Signal Processing Toolbox
- Python ≥ 3.9: `pip install -r requirements.txt`
- R ≥ 4.1 with `lme4`, `lmerTest`, `emmeans`, `openxlsx`
