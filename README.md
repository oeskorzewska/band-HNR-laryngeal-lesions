# Band-specific HNR in repeated sustained vowels of patients with laryngeal lesions

Code for the analysis in *"Band-specific harmonics-to-noise features in repeated sustained vowels
of patients with laryngeal lesions"*. The pipeline computes harmonics-to-noise ratio (HNR) in
formant-defined frequency bands for each production of a sustained /a/, and tests with linear
mixed-effects models whether the change across repeated productions differs between benign
lesions, dysplasia and laryngeal squamous cell carcinoma.

**The recordings and clinical data are not included in this repository (patient data).**

## Method in short
- **F0 and formants** – Praat via parselmouth. F0: `To Pitch (cc)`, 10 ms step, per-patient
  range [0.75·Q1, 1.5·Q3] from a first pass at 60–700 Hz. Formants: Burg (25 ms window,
  10 ms step, 5 formants, ceiling 5000 Hz men / 5500 Hz women) + `Track...`; frames with
  F2 − F1 < 250 Hz or F1 above 1000 Hz (men) / 1150 Hz (women) are rejected; 11-frame running median.
- **Band limits** – median F1–F4 over the frames of a segment: b0 = [F0/2, F1), b1 = [F1, F2),
  b2 = [F2, F3), b3 = [F3, F4), b4 = [F4, 5 kHz), b5 = [5 kHz, fs/2).
- **Band HNR** – in non-overlapping 50 ms voiced windows: least-squares harmonic model with refined
  F0; noise = Hann-windowed periodogram of the residual (degrees-of-freedom corrected).
  HNR_b = 10·log10(Σ harmonic power / Σ noise power) over voiced windows.
  18 features: 6 band HNRs, overall HNR, 6 subtractive (HNR_b − HNR_overall), 5 adjacent-band differences.
- **Standard measures** – jitter (local, RAP, PPQ5), shimmer (local, local dB, APQ3, APQ5), CPPS (Praat).
- **Statistics** – per feature `value ~ diagnosis * repetition + (1 | patient) + (1 | sex)`
  (lme4/lmerTest, REML, Satterthwaite df, emmeans); Benjamini–Hochberg FDR within each family.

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
| 6 | `Rscript R/run_lme.R` | `results/lme_hnr/`, `results/lme_standard/` |
| 7 | `python python/fig_trajectories.py` | `results/figures/fig_trajectories.pdf` |


## Input data
Put the data in `input_data/` (ignored by git):
```
input_data/
  audio/          one WAV file per production of /a/ (mono or stereo, 22 050 Hz)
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
