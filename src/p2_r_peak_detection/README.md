# Pan-Tompkins-Based R-Peak Detection

## Project Overview

Implemented a Pan-Tompkins-based R-peak detection algorithm using the MIT-BIH Arrhythmia Database.

This module focuses on ECG signal processing, R-peak detection, and detector performance evaluation.

## Algorithm Implementation

The implemented processing stages are:

1. **Band-pass filtering:** 5–15 Hz
2. **Five-point derivative**
3. **Squaring**
4. **Moving window integration:** 150 ms
5. **Adaptive thresholding:** SPKI and NPKI
6. **Search-back mechanism**
7. **R-peak localization**
8. **Refractory period:** 300 ms

## Dataset

- Dataset: MIT-BIH Arrhythmia Database
- Sampling frequency: 360 Hz
- Total records evaluated: 44
- DS1: 22 records
- DS2: 22 records

Records 102, 104, 107, and 217 were excluded according to the project dataset selection.

## Performance Evaluation

The detector was evaluated using:

- True Positives (TP)
- False Positives (FP)
- False Negatives (FN)
- Sensitivity
- Positive Predictivity (PPV)

A matching tolerance of ±150 ms was used to compare detected R-peaks with reference annotations.

### Overall Results

| Metric | DS1 | DS2 | Overall |
|---|---:|---:|---:|
| TP | 50,821 | 49,643 | 100,464 |
| FP | 266 | 142 | 408 |
| FN | 200 | 69 | 269 |
| Sensitivity | 99.61% | 99.86% | **99.73%** |
| PPV | 99.48% | 99.71% | **99.60%** |

These numbers use the MLII lead of every record (from `data/processed`).
The first evaluation read channel 1, which is lead V5 in record 114; with
MLII, record 114 improves from Se 98.94% / PPV 98.73% to 99.95% / 99.95%.
DS2 is unchanged.

## Results

The algorithm was tested on all 44 selected MIT-BIH records.

- Overall Sensitivity: **99.73%**
- Overall Positive Predictivity: **99.60%**
- Total True Positives: 100,464
- Total False Positives: 408
- Total False Negatives: 269

Detailed per-record performance metrics are written to
`results/pan_tompkins_results_44_records.csv`.

## Project Files

- `pan_tompkins_detector.m` – Main R-peak detection function.
- `evaluate_p2_44_records.m` – 44-record evaluation used by the pipeline.
- `detect_rpeaks.m` – Detection and metrics for one record, optional figure.
- `run_p2_demo.m` – Figure of every Pan-Tompkins stage for one record.
- `match_rpeaks.m` – ±150 ms one-to-one matching of detected and reference peaks.
- `evaluate_detector.m`, `main.m`, `pan_tompkins_record100.m` – Original
  MATLAB Online scripts (`/MATLAB Drive` paths, channel 1); not used by the pipeline.
- `pan_tompkins_results_44_records.csv` – Results of the first (channel 1) evaluation.

## Scope

This module covers R-peak detection and detector performance evaluation. ECG segmentation, feature extraction, and heartbeat classification are handled by other project modules.
