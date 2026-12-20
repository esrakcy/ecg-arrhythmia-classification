# Part 1 – Data loading & filtering
Loads the MLII lead and beat annotations of the 44 MIT-BIH records (WFDB Toolbox),
maps beat labels to AAMI classes, splits DS1/DS2, and removes baseline wander and
high-frequency noise (Butterworth HP 0.5 Hz + LP 40 Hz, 4th order, `filtfilt`).

- `prepare_data.m` – writes `data/processed/<rec>.mat` and `results/class_distribution.csv`
- `ecg_filter.m` – the filter used by the whole pipeline
- `explore_record.m`, `filter_design.m` – spectrum analysis and filter design figures
