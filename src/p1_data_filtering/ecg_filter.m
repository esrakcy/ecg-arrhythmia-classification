function [ecg_filt, hp, lp] = ecg_filter(ecg, fs)
%ECG_FILTER Remove baseline wander and high-frequency noise from an ECG.
%   ecg_filt = ECG_FILTER(ecg, fs) applies a 4th-order Butterworth
%   high-pass filter (0.5 Hz) and a 4th-order Butterworth low-pass
%   filter (40 Hz) with zero-phase filtering (filtfilt).
%
%   Inputs:
%     ecg - ECG signal (vector, mV)
%     fs  - sampling frequency (Hz)
%
%   Outputs:
%     ecg_filt - filtered signal, same size as ecg
%     hp, lp   - the designed filter objects (e.g. to plot their responses)
%
%   The design choices are explained in filter_design.m.

hp = designfilt('highpassiir', 'FilterOrder', 4, ...
    'HalfPowerFrequency', 0.5, 'SampleRate', fs);
lp = designfilt('lowpassiir', 'FilterOrder', 4, ...
    'HalfPowerFrequency', 40, 'SampleRate', fs);

ecg_filt = filtfilt(lp, filtfilt(hp, ecg));
end