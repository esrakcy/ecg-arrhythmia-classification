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
| TP | 50,802 | 49,643 | 100,445 |
| FP | 289 | 142 | 431 |
| FN | 219 | 69 | 288 |
| Sensitivity | 99.57% | 99.86% | **99.71%** |
| PPV | 99.43% | 99.71% | **99.57%** |

## Results

The algorithm was tested on all 44 selected MIT-BIH records.

- Overall Sensitivity: **99.71%**
- Overall Positive Predictivity: **99.57%**
- Total True Positives: 100,445
- Total False Positives: 431
- Total False Negatives: 288

Detailed per-record performance metrics are available in:

`pan_tompkins_results_44_records.csv`

## Project Files

- `pan_tompkins_detector.m` – Main R-peak detection function.
- `pan_tompkins_record100.m` – Initial record 100 test.
- `main.m` – Main execution script.
- `pan_tompkins_results_44_records.csv` – Performance results for all 44 records.

## Scope

This module covers R-peak detection and detector performance evaluation. ECG segmentation, feature extraction, and heartbeat classification are handled by other project modules.
