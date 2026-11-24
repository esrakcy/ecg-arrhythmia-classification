clc; clear; close all;

% =========================================================================
% STEP 1: READ REFERENCE ANNOTATIONS (.atr) & MAP TO AAMI CLASSES
% =========================================================================

record_name = '100';
atr_file = [record_name, '.atr'];

% 1. Read binary annotation file
fid = fopen(atr_file, 'r');
raw_bytes = fread(fid, [2, Inf], 'uint8')';
fclose(fid);

% MIT-BIH Annotation Codes Dictionary (Standard WFDB mapping)
% Code 1:'N', 2:'L', 3:'R', 4:'a', 5:'V', 6:'F', 7:'J', 8:'A', 
% 9:'S', 10:'E', 11:'j', 12:'/', 13:'Q', 34:'e', 38:'f'
code_map = containers.Map('KeyType', 'double', 'ValueType', 'char');
code_map(1) = 'N'; code_map(2) = 'L'; code_map(3) = 'R'; code_map(4) = 'a';
code_map(5) = 'V'; code_map(6) = 'F'; code_map(7) = 'J'; code_map(8) = 'A';
code_map(9) = 'S'; code_map(10) = 'E'; code_map(11) = 'j'; code_map(12) = '/';
code_map(13) = 'Q'; code_map(34) = 'e'; code_map(38) = 'f';

ref_r_indices = [];
mit_symbols = {};
current_sample = 0;
i = 1;

while i <= size(raw_bytes, 1)
    byte1 = raw_bytes(i, 1);
    byte2 = raw_bytes(i, 2);
    
    ann_code = bitshift(byte2, -2); % Upper 6 bits: annotation type
    time_diff = bitshift(bitand(byte2, 3), 8) + byte1; % Lower 10 bits: sample interval
    
    if ann_code == 59 % SKIP (extra interval bytes)
        skip_val = bitshift(raw_bytes(i+1, 2), 8) + raw_bytes(i+1, 1);
        skip_val = bitshift(skip_val, 16) + bitshift(raw_bytes(i+2, 2), 8) + raw_bytes(i+2, 1);
        current_sample = current_sample + skip_val;
        i = i + 3;
        continue;
    elseif ann_code == 60 || ann_code == 61 || ann_code == 62 % NUM, SUB, CHN
        i = i + 1;
        continue;
    elseif ann_code == 63 % AUX (auxiliary text string)
        aux_len = time_diff;
        i = i + 1 + ceil(aux_len / 2);
        continue;
    elseif ann_code == 0 && time_diff == 0 % End of file
        break;
    end
    
    current_sample = current_sample + time_diff;
    
    % Keep only valid heartbeat annotations
    if isKey(code_map, ann_code)
        ref_r_indices(end+1, 1) = current_sample;
        mit_symbols{end+1, 1} = code_map(ann_code);
    end
    i = i + 1;
end

% 2. Map MIT-BIH Symbols to 4 AAMI Classes (N, S, V, F)
aami_labels = cell(size(mit_symbols));
valid_mask = true(size(mit_symbols));

for k = 1:length(mit_symbols)
    sym = mit_symbols{k};
    if ismember(sym, {'N', 'L', 'R', 'e', 'j'})
        aami_labels{k} = 'N';
    elseif ismember(sym, {'A', 'a', 'J', 'S'})
        aami_labels{k} = 'S';
    elseif ismember(sym, {'V', 'E'})
        aami_labels{k} = 'V';
    elseif strcmp(sym, 'F')
        aami_labels{k} = 'F';
    else
        valid_mask(k) = false; % Exclude Q / Paced / Unknown beats
    end
end

ref_r_indices = ref_r_indices(valid_mask);
aami_labels = categorical(aami_labels(valid_mask));

% 3. Display Class Distribution Summary
fprintf('--- Record %s AAMI Class Distribution ---\n', record_name);
summary(aami_labels);