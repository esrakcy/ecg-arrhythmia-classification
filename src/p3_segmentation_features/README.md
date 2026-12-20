# Part 3 – Segmentation & features
Beat windowing around R-peaks (−250 ms … +400 ms on Part 1's filtered MLII signal);
RR, morphology and wavelet (db4, level-4 approximation) features, z-score normalised
with DS1 statistics. Class Q is excluded (too few beats).

- `run_full_dataset_pipeline.m` – writes `results/features/DS1_train_features.mat`
  and `DS2_test_features.mat`
- `step4_visuals_and_importance.m` – MRMR feature ranking, RR boxplot and mean
  beat morphology figures (`results/figures/`)
- `check_p3_uses_p1_data.m` – checks that the features come from Part 1's `ecg_filt`
- `step2_read_annotations.m`, `step3_extract_all_features.m` – record-100 prototypes
