
%% EVALUATE DETECTOR - ALL 44 MIT-BIH RECORDS
% Person 2: R-peak detection performance evaluation

clearvars -except ecg114 Fs114 detected114_test
clc;

%% Paths

projectFolder = '/MATLAB Drive/WFDB_Project';
dataFolder = fullfile(projectFolder,'MIT_BIH_Data');
codeFolder = fullfile(projectFolder,'mcode');

addpath(genpath(codeFolder));
addpath(genpath(fullfile(projectFolder,'src')));

cd(dataFolder);

%% Dataset

DS1 = {'101','106','108','109','112','114','115','116', ...
       '118','119','122','124','201','203','205','207', ...
       '208','209','215','220','223','230'};

DS2 = {'100','103','105','111','113','117','121','123', ...
       '200','202','210','212','213','214','219','221', ...
       '222','228','231','232','233','234'};

all_records = [DS1 DS2];

%% Valid beat annotation symbols

valid_symbols = {'N','L','R','B','A','a','J','S', ...
                 'V','r','F','e','j','n','E','/','f','Q','?'};

%% Evaluation settings

Fs_expected = 360;
tolerance = round(0.150*Fs_expected);

num_records = length(all_records);

TP_all = zeros(num_records,1);
FP_all = zeros(num_records,1);
FN_all = zeros(num_records,1);

detected_all = zeros(num_records,1);
reference_all = zeros(num_records,1);

sensitivity_all = zeros(num_records,1);
ppv_all = zeros(num_records,1);

dataset_all = strings(num_records,1);

%% Process all records

for r = 1:num_records

    record = all_records{r};

    fprintf('\nProcessing record %s (%d/%d)\n', ...
        record,r,num_records);

    % Identify dataset
    if ismember(record,DS1)
        dataset_all(r) = "DS1";
    else
        dataset_all(r) = "DS2";
    end

    % Read ECG
    [ecg,Fs,tm] = rdsamp(record,1);

    if Fs ~= Fs_expected
        error('Unexpected sampling frequency in record %s.',record);
    end

    % Run detector
    [detected,info] = pan_tompkins_detector(ecg,Fs);

    % Read reference annotations
    [ann,anntype] = rdann(record,'atr');

    % Filter valid beat annotations
    symbols = strtrim(cellstr(anntype));
    valid = ismember(symbols,valid_symbols);

    % WFDB already returns MATLAB-compatible sample indices
    reference = ann(valid);

    detected = sort(detected(:));
    reference = sort(reference(:));

    %% One-to-one chronological matching

    tol = round(0.150*Fs);

    i = 1;
    j = 1;

    TP = 0;
    FP = 0;
    FN = 0;

    while i <= length(detected) && j <= length(reference)

        difference = detected(i)-reference(j);

        if abs(difference) <= tol

            TP = TP+1;
            i = i+1;
            j = j+1;

        elseif difference < -tol

            FP = FP+1;
            i = i+1;

        else

            FN = FN+1;
            j = j+1;

        end
    end

    FP = FP + length(detected)-i+1;
    FN = FN + length(reference)-j+1;

    %% Store results

    TP_all(r) = TP;
    FP_all(r) = FP;
    FN_all(r) = FN;

    detected_all(r) = length(detected);
    reference_all(r) = length(reference);

    if TP+FN > 0
        sensitivity_all(r) = 100*TP/(TP+FN);
    end

    if TP+FP > 0
        ppv_all(r) = 100*TP/(TP+FP);
    end

    fprintf('Reference: %d | Detected: %d\n', ...
        length(reference),length(detected));

    fprintf('TP: %d | FP: %d | FN: %d\n',TP,FP,FN);

    fprintf('Sensitivity: %.2f%% | PPV: %.2f%%\n', ...
        sensitivity_all(r),ppv_all(r));

end

%% Create results table

Results = table( ...
    string(all_records(:)), ...
    dataset_all, ...
    reference_all, ...
    detected_all, ...
    TP_all, ...
    FP_all, ...
    FN_all, ...
    sensitivity_all, ...
    ppv_all, ...
    'VariableNames', ...
    {'Record','Dataset','Reference','Detected', ...
     'TP','FP','FN','Sensitivity','PPV'});

fprintf('\n====================================\n');
fprintf('ALL RECORD RESULTS\n');
fprintf('====================================\n');

disp(Results);

%% Aggregate performance - DS1, DS2 and overall

groups = ["DS1";"DS2";"Overall"];

fprintf('\n====================================\n');
fprintf('AGGREGATE PERFORMANCE\n');
fprintf('====================================\n');

for g = 1:3

    if g == 1
        idx = dataset_all == "DS1";
        group_name = 'DS1';

    elseif g == 2
        idx = dataset_all == "DS2";
        group_name = 'DS2';

    else
        idx = true(num_records,1);
        group_name = 'OVERALL';
    end

    total_TP = sum(TP_all(idx));
    total_FP = sum(FP_all(idx));
    total_FN = sum(FN_all(idx));

    total_sensitivity = 100*total_TP/(total_TP+total_FN);
    total_ppv = 100*total_TP/(total_TP+total_FP);

    fprintf('\n%s\n',group_name);
    fprintf('TP: %d\n',total_TP);
    fprintf('FP: %d\n',total_FP);
    fprintf('FN: %d\n',total_FN);
    fprintf('Sensitivity: %.2f%%\n',total_sensitivity);
    fprintf('PPV: %.2f%%\n',total_ppv);

end

%% Save results

writetable(Results,'pan_tompkins_results_44_records.csv');

fprintf('\nResults saved to pan_tompkins_results_44_records.csv\n');
