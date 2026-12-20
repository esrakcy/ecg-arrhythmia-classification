# Part 4 – Classification
RUSBoost ensemble (150 decision trees, random under-sampling of the majority
classes) trained on DS1 and applied to DS2 (inter-patient). Each beat is also
described relative to its own record: RR intervals divided by the record's
median RR, morphology features minus the record's median. No labels are used
for this, so it is valid for an unseen patient.

The model was chosen with leave-one-record-out cross-validation on DS1 only
(macro F1 over N, S, V, F):

| Features | Classifier | Se N | Se S | Se V | Se F | macro F1 |
|---|---|---:|---:|---:|---:|---:|
| Part 3 features | weighted LDA (first baseline) | 0.545 | 0.151 | 0.600 | 0.700 | 0.332 |
| record-normalised | weighted LDA | 0.889 | 0.388 | 0.513 | 0.481 | 0.469 |
| Part 3 features | RUSBoost | 0.855 | 0.564 | 0.875 | 0.203 | 0.478 |
| record-normalised | bagged trees, uniform prior | 0.968 | 0.315 | 0.928 | 0.000 | 0.530 |
| **record-normalised** | **RUSBoost** | 0.938 | 0.789 | 0.832 | 0.428 | **0.612** |

- `classify_beats.m` – writes `results/tahmin.mat` (`yPred`, `score`) and
  `results/classifier_model.mat`; `classify_beats(..., 'lda')` runs the LDA baseline
- `classify_beats_old.m`, `run_lda_k3.m` – earlier experiments, not used by the pipeline
