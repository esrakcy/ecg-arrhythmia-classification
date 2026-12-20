# Part 5 – Evaluation
Confusion matrix, accuracy and per-class precision (+P), recall (Se) and F1 on DS2,
plus an error analysis per DS2 record (patient).

- `evaluate_beats.m` – prints the metrics table and saves
  - `results/figures/confusion_matrix_DS2.png`
  - `results/p5_per_record_errors.csv` – per record: beats, accuracy, and for
    N/S/V/F the true beats, detected beats (TP) and Se
  - `results/figures/p5_per_record_se.png` – heatmap of Se per record and class
    (cells with fewer than 5 beats of a class are left empty)

What the per-record analysis shows (RUSBoost):
- Almost all missed S beats are in record 232 (1,381 S beats, 12 detected).
- Records 202 and 222 have the lowest N sensitivity (62% and 65%): many normal
  beats are called S. Both records contain atrial fibrillation / flutter
  episodes, where irregular RR intervals look premature.
- V sensitivity is low in records 105 (46%) and 213 (39%).
