# ECG Arrhythmia Classification (MIT-BIH)

Signals & Systems course project. We build an end-to-end pipeline that
labels every heartbeat in a single-lead ECG as one of the AAMI classes
(N, S, V, F, Q), using the MIT-BIH Arrhythmia Database.

## Team

| Person | Module | Folder |
|---|---|---|
| Esra Akçay (@esrakcy) | Data loading & filtering | `src/p1_data_filtering` |
| Sudenaz Kır (@sudenazkr48) | R-peak detection | `src/p2_r_peak_detection` |
| Sudenur Balkan (@sudenurbalkan) | Segmentation & features | `src/p3_segmentation_features` |
| Sümeyye Çirkin (@cknsmyy) | Classification | `src/p4_classification` |
| Beril Yıldırım (@berilyildirimm) | Evaluation & app integration | `src/p5_evaluation` |

## Pipeline

Raw ECG → Filtering → R-peak detection → Beat segmentation →
Feature extraction → Classification → Evaluation

## Setup

1. Install MATLAB with the Signal Processing Toolbox.
2. Install the WFDB Toolbox for MATLAB (PhysioNet).
3. Create a `data/` folder in the project root and download the
   MIT-BIH Arrhythmia Database into it. This folder is ignored by Git.

## Dataset split (inter-patient, de Chazal et al. 2004)

Paced records 102, 104, 107, 217 are excluded.

- **DS1 (training):** 101, 106, 108, 109, 112, 114, 115, 116, 118, 119,
  122, 124, 201, 203, 205, 207, 208, 209, 215, 220, 223, 230
- **DS2 (test):** 100, 103, 105, 111, 113, 117, 121, 123, 200, 202, 210,
  212, 213, 214, 219, 221, 222, 228, 231, 232, 233, 234

DS2 is used only once, for the final evaluation.

## Data format (output of Person 1)

One `.mat` file per record, e.g. `data/processed/100.mat`, containing:

| Variable | Type | Description |
|---|---|---|
| `record_id` | string | Record number, e.g. `"100"` |
| `fs` | double | Sampling frequency (360 Hz) |
| `ecg_raw` | N×1 double | Raw MLII lead (mV) |
| `ecg_filt` | N×1 double | Filtered signal |
| `r_peaks` | M×1 double | Reference R-peak sample indices (1-based) |
| `labels` | M×1 char | AAMI class of each beat (N/S/V/F/Q) |
| `split` | string | `"DS1"` or `"DS2"` |

## Rules

- Everything in the repo is written in English.
- Never commit raw data.
- Write clear commit messages, e.g. `Add notch filter for 60 Hz noise`.

