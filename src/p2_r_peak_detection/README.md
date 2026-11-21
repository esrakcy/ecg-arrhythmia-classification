# Person 2 – R-peak detection
Implemented a Pan-Tompkins-based R-peak detection algorithm using the MIT-BIH Arrhythmia Database.
Implemented steps:

5–15 Hz band-pass filtering
Five-point derivative
Squaring
150 ms moving window integration
Adaptive thresholding (SPKI/NPKI)
Basic search-back
R-peak localization
Performance evaluation (TP, FP, FN, Sensitivity, Positive Predictivity)
Detection timing error analysis
Initial test: MIT-BIH record 100, sampled at 360 Hz.
Initial reported results: 100% Sensitivity and 100% Positive Predictivity. These results are preliminary and require validation across the remaining records.
