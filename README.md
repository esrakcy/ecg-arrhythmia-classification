# ECG Arrhythmia Classification (MIT-BIH)

Signals & Systems course project. We build an end-to-end MATLAB pipeline that
labels every heartbeat in a single-lead (MLII) ECG as one of the AAMI classes
(N, S, V, F, Q), using the MIT-BIH Arrhythmia Database.

## Pipeline

Raw ECG → Filtering → R-peak detection → Beat segmentation →
Feature extraction → Classification → Evaluation

## Project parts

| Part | Module | Folder | Main entry point |
|---|---|---|---|
| Part 1 | Data loading & filtering | `src/p1_data_filtering` | `prepare_data.m` |
| Part 2 | R-peak detection (Pan-Tompkins) | `src/p2_r_peak_detection` | `evaluate_p2_44_records.m` |
| Part 3 | Segmentation & features | `src/p3_segmentation_features` | `run_full_dataset_pipeline.m` |
| Part 4 | Classification (RUSBoost) | `src/p4_classification` | `classify_beats.m` |
| Part 5 | Evaluation | `src/p5_evaluation` | `evaluate_beats.m` |
| All | Runs Part 1 → Part 5 | `src` | `run_full_project_pipeline.m` |

**Contributors:** Esra Akçay (@esrakcy), Sudenaz Kır (@sudenazkr48),
Sudenur Balkan (@sudenurbalkan), Sümeyye Çirkin (@cknsmyy),
Beril Yıldırım (@berilyildirimm)

## Requirements

- MATLAB **R2020a or newer** (`exportgraphics`); tested with R2026b
- Signal Processing Toolbox: `designfilt`, `filtfilt`, `butter`, `findpeaks`
- Wavelet Toolbox: `wavedec`, `appcoef`
- Statistics and Machine Learning Toolbox: `fitcensemble`, `fitcdiscr`, `fscmrmr`,
  `confusionmat`, `confusionchart`, `skewness`, `kurtosis`, `boxplot`
- [WFDB Toolbox for MATLAB](https://physionet.org/content/wfdb-matlab/)
  (`rdsamp`, `rdann`). Only Part 1 needs it.

## Setup

1. Install MATLAB and the toolboxes above.
2. Download the [MIT-BIH Arrhythmia Database](https://physionet.org/content/mitdb/)
   into `data/mitdb/` (files `100.dat`, `100.hea`, `100.atr`, …).
   The `data/` folder is ignored by Git.
3. Add the WFDB Toolbox to the MATLAB path.

## How to run

From the project root in MATLAB:

```matlab
addpath('src'); summary = run_full_project_pipeline();
```

The first run creates `data/processed/` (Part 1) and `results/features/`
(Part 3) if they are missing; later runs reuse them. To force a step:

```matlab
summary = run_full_project_pipeline(struct('run_p1', true, 'run_p3', true));
```

Optional Part 2 figures for the slides (detection on one record and the
Pan-Tompkins processing stages):

```matlab
summary = run_full_project_pipeline(struct('run_p2_single', true, ...
    'run_p2_demo', true, 'save_p2_figures', true, 'p2_record_id', '100'));
```

### Outputs

| File | Created by |
|---|---|
| `data/processed/<rec>.mat` | Part 1 |
| `results/class_distribution.csv` | Part 1 |
| `results/pan_tompkins_results_44_records.csv` | Part 2 |
| `results/features/DS1_train_features.mat`, `DS2_test_features.mat` | Part 3 |
| `results/tahmin.mat` (`yPred`, `score`), `results/classifier_model.mat` | Part 4 |
| `results/figures/confusion_matrix_DS2.png`, `p5_per_record_se.png`, `results/p5_per_record_errors.csv` | Part 5 |
| `results/figures/fig1_feature_importance.png`, `fig2_rr_distribution.png`, `fig3_mean_morphologies.png` | Part 3 analysis |
| `results/figures/table_p2_aggregate.png`, `table_p3_pipeline_summary.png`, `table_p5_metrics.png` | summary tables |
| `results/figures/p2_record<id>_detection.png`, `p2_record<id>_stages.png`, `results/p2_record<id>_rpeaks.csv` | optional Part 2 steps |

## Results

**R-peak detection (Part 2), 44 records, ±150 ms:** Se 99.73%, PPV 99.60%.

**Beat classification (Parts 4–5), DS2 (49,641 beats), RUSBoost:**
accuracy 88.5%.

| Class | Beats | Se (recall) | +P (precision) | F1 |
|---|---:|---:|---:|---:|
| N | 44,198 | 91.3% | 96.4% | 0.937 |
| S | 1,836 | 21.6% | 11.1% | 0.147 |
| V | 3,219 | 91.5% | 85.2% | 0.882 |
| F | 388 | 65.5% | 34.2% | 0.449 |

The first baseline (weighted LDA on the Part 3 features) reached 51.4%.
The model was chosen with cross-validation on DS1 only (see
`src/p4_classification/README.md`); DS2 was used once, for this table.

**Known limitation – class S.** 1,381 of the 1,836 DS2 S beats come from
record 232, where 78% of all beats are S. The per-record normalisation
uses the record's median beat as "normal", so in this record the S beats
look normal and only 12 are detected. In the other DS2 records 367 of
455 S beats (81%) are detected.

## Dataset split (inter-patient, de Chazal et al. 2004)

Paced records 102, 104, 107, 217 are excluded.

- **DS1 (training):** 101, 106, 108, 109, 112, 114, 115, 116, 118, 119,
  122, 124, 201, 203, 205, 207, 208, 209, 215, 220, 223, 230
- **DS2 (test):** 100, 103, 105, 111, 113, 117, 121, 123, 200, 202, 210,
  212, 213, 214, 219, 221, 222, 228, 231, 232, 233, 234

DS2 is used only once, for the final evaluation. Feature normalisation
(z-score) uses DS1 statistics only.

**Class Q is excluded on purpose.** After removing the paced records only
8 (DS1) and 7 (DS2) Q beats remain, far too few to train or evaluate a
classifier. Part 3 drops them after feature extraction, so the Q row of the
DS2 results is empty by design.

## Data format (output of Part 1)

One `.mat` file per record, e.g. `data/processed/100.mat`, containing:

| Variable | Type | Description |
|---|---|---|
| `record_id` | string | Record number, e.g. `"100"` |
| `fs` | double | Sampling frequency (360 Hz) |
| `ecg_raw` | N×1 double | Raw MLII lead (mV); channel 2 in record 114 |
| `ecg_filt` | N×1 double | Filtered signal (Butterworth HP 0.5 Hz + LP 40 Hz, 4th order, zero-phase) |
| `r_peaks` | M×1 double | Reference R-peak sample indices (1-based) |
| `labels` | M×1 char | AAMI class of each beat (N/S/V/F/Q) |
| `orig_labels` | M×1 char | Original MIT-BIH beat code of each beat (N, L, R, A, V, …) |
| `split` | string | `"DS1"` or `"DS2"` |

Parts 2 and 3 read these files. Part 3 falls back to the raw files in
`data/mitdb/` only if `data/processed/` does not exist.

## Other files

These are kept from development but are not used by the pipeline:

- `src/p2_r_peak_detection/evaluate_detector.m`, `main.m`,
  `pan_tompkins_record100.m`: the original Part 2 scripts, written for
  MATLAB Online (`/MATLAB Drive/...` paths, channel 1). They are replaced by
  `evaluate_p2_44_records.m`, `detect_rpeaks.m` and `run_p2_demo.m`, which
  run the same detector and matching on the MLII lead.
- `src/p3_segmentation_features/step2_read_annotations.m`,
  `step3_extract_all_features.m`: single-record (100) prototypes of Part 3.
- `src/p3_segmentation_features/DS1_train_features.mat`, `DS2_test_features.mat`
  and `fig*.png`: older outputs made from the raw channel-1 ADC signal.
  The current outputs are in `results/features/` and `results/figures/`.
- `src/p4_classification/classify_beats_old.m`, `run_lda_k3.m`: earlier
  classifier experiments.
