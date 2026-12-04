%% RUN_02_DIAGNOSES  Step 2: load clinical data and match them to the recordings.
%   Input:   input_data/clinical.csv, data/interim/segments_raw.mat (run_01_load)
%   Output:  data/interim/patients.mat, data/interim/patients.csv
%            (one row per patient with recordings; column 'included')

clear; clc;
addpath(genpath(fileparts(mfilename('fullpath'))));
cfg = config_glos();

S = load(fullfile(cfg.interim_dir, 'segments_raw.mat'), 'T');
T = S.T;
P = load_clinical(cfg);

% every patient with a recording must have a row in clinical.csv
pa = unique(T.patient_num);
noDx = setdiff(pa, P.patient_num);
if ~isempty(noDx)
    error('glos:noDx', 'Patients with recordings but no clinical data: %s', mat2str(noDx'));
end
noAudio = setdiff(P.patient_num, pa);
if ~isempty(noAudio)
    fprintf('Clinical rows without recordings (skipped): %s\n', mat2str(noAudio'));
end
P = P(ismember(P.patient_num, pa), :);

[~, loc] = ismember(T.patient_num, P.patient_num);
P.n_segments = accumarray(loc, 1, [height(P) 1]);

summarize_clinical(P, cfg);

save(fullfile(cfg.interim_dir, 'patients.mat'), 'P');
writetable(P, fullfile(cfg.interim_dir, 'patients.csv'));
fprintf('Saved: %s\n', fullfile(cfg.interim_dir, 'patients.mat'));
