# CLAUDE.md – project context

ECG arrhythmia classification, Signals & Systems team project (ESTÜ Electrical-Electronics
Engineering). MATLAB pipeline on the MIT-BIH Arrhythmia Database: each beat of the MLII
lead → AAMI class (N, S, V, F, Q). Inter-patient split (de Chazal 2004, DS1 train / DS2
test, paced records 102, 104, 107, 217 excluded). Deliverables: English slides and a
working product (code / simple app in `app/`).

## Working with the user (Esra)
- Talk in **Turkish**. Code comments and READMEs in **English**.
- Esra is learning to code: explain what / why / how before changing code; keep
  changes small and summarise them afterwards.
- Never `git push` or commit; Esra commits and pushes from GitHub Desktop.
  `git` is not on PATH: use GitHub Desktop's bundled git,
  `%LOCALAPPDATA%\GitHubDesktop\app-<version>\resources\app\git\cmd\git.exe`
  (the version folder changes when GitHub Desktop updates).
- Never delete files or folders of former team members; mark unused files as legacy.
- Team is now 3 people; folders are "parts" (p1 = Part 1 …), not persons.
  Folder names stay as they are.

## Structure
- `src/run_full_project_pipeline.m` – runs Part 1 → Part 5 (entry point)
- Part 1 `src/p1_data_filtering` → `data/processed/<rec>.mat`
  (`record_id, fs, ecg_raw, ecg_filt, r_peaks, labels, orig_labels, split`)
- Part 2 `src/p2_r_peak_detection` – `pan_tompkins_detector(ecg, Fs)`,
  `evaluate_p2_44_records`, `detect_rpeaks`, `run_p2_demo`, `match_rpeaks`
- Part 3 `src/p3_segmentation_features` → `results/features/DS{1,2}_*_features.mat`
- Part 4 `src/p4_classification/classify_beats.m` → `results/tahmin.mat`,
  `results/classifier_model.mat` (model + preprocessing, for the app)
- Part 5 `src/p5_evaluation/evaluate_beats.m` → `results/figures/` (confusion matrix,
  per-record Se heatmap) and `results/p5_per_record_errors.csv`
- `data/` is git-ignored (`data/mitdb`, `data/processed` exist locally).
- Each function finds the project root from its own file location (no `/MATLAB Drive`).

## Decisions
- Q class excluded in Part 3 (8 DS1 / 7 DS2 beats); dropped after feature extraction so
  neighbouring RR intervals stay correct. Documented in README.
- AAMI label mapping is case-sensitive ('e','j' → N; 'E' → V; 'J' → S); identical copies
  in `classify_beats.m` and `evaluate_beats.m`.
- Part 4 classifier: RUSBoost (150 trees, MaxNumSplits 30, LR 0.1, rng seed 1) on
  record-normalised features (RR / record median RR, morphology − record median).
  Chosen by leave-one-record-out CV on DS1 (macro F1 0.612); DS2 acc 88.5%.
  Known weakness: S in record 232 (78% of its beats are S). Do not tune on DS2.
  `classify_beats(..., 'lda')` keeps the weighted-LDA baseline (DS2 acc 51.4%).
- Part 2 evaluation uses the MLII lead from `data/processed` (the original MATLAB Online
  scripts read channel 1, which is wrong for record 114).

## Environment
- MATLAB R2026b at `C:\Program Files\MATLAB\R2026b\bin\matlab.exe` (`-batch` works);
  minimum R2020a. Toolboxes: Signal Processing, Wavelet, Statistics and ML; WFDB (Part 1).
- Run: `addpath('src'); summary = run_full_project_pipeline();` from the project root.

## Next phases
- Simple app / interface (`app/`) and the English presentation and report (`docs/`).
