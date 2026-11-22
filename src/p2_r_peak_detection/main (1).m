
clc;
clear;
close all;

%% 1. Project paths

projectFolder = '/MATLAB Drive/WFDB_Project';

dataFolder = fullfile(projectFolder,'MIT_BIH_Data');
mcodeFolder = fullfile(projectFolder,'mcode');

addpath(genpath(mcodeFolder));
addpath(genpath(fullfile(projectFolder,'src')));

%% 2. Load ECG record

recordID = '100';

cd(dataFolder);
[ecg, Fs, tm] = rdsamp(recordID,1);

%% 3. Run Pan-Tompkins detector

[detected_peaks, info] = pan_tompkins_detector(ecg,Fs);

fprintf('Record: %s\n',recordID);
fprintf('Sampling frequency: %d Hz\n',Fs);
fprintf('Detected R peaks: %d\n',length(detected_peaks));

%% 4. Plot raw and filtered ECG

figure;

subplot(2,1,1);
plot(tm,ecg);
title('Raw ECG Signal');
xlabel('Time (s)');
ylabel('Amplitude');
grid on;

subplot(2,1,2);
plot(tm,info.filtered_ecg);
title('Filtered ECG Signal (5-15 Hz)');
xlabel('Time (s)');
ylabel('Amplitude');
grid on;

%% 5. Plot intermediate processing stages

figure;

subplot(3,1,1);
plot(tm,info.derivative_ecg);
title('Five-point Derivative');
grid on;

subplot(3,1,2);
plot(tm,info.squared_ecg);
title('Squared ECG');
grid on;

subplot(3,1,3);
plot(tm,info.integrated_ecg);
title('Moving Window Integration');
xlabel('Time (s)');
grid on;

%% 6. Plot detected R peaks

figure;

plot(tm,ecg);
hold on;

plot(tm(detected_peaks), ...
     ecg(detected_peaks),'ro');

title(['Detected R Peaks - Record ',recordID]);
xlabel('Time (s)');
ylabel('Amplitude');
legend('ECG Signal','Detected R Peaks');
grid on;

%% 7. Read reference annotations

[ann,anntype] = rdann(recordID,'atr');

valid_symbols = {'N','L','R','B','A','a','J','S', ...
                 'V','r','F','e','j','n','E','/','f','Q','?'};

symbols = strtrim(cellstr(anntype));
valid = ismember(symbols,valid_symbols);

reference_peaks = ann(valid);

%% 8. Display detection information

fprintf('\n--- RECORD %s ---\n',recordID);
fprintf('Reference beats: %d\n',length(reference_peaks));
fprintf('Detected beats: %d\n',length(detected_peaks));
fprintf('Refractory period: 300 ms\n');
