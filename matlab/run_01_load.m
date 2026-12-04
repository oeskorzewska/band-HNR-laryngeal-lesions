%% RUN_01_LOAD  Step 1: load the /a/ segments and run basic quality checks.
%   Input:   input_data/audio/*.wav, input_data/manifest.csv
%   Output:  data/interim/segments_raw.mat  (table T with signals)
%            data/interim/segments_qc.csv   (same table without signals)

clear; clc;
addpath(genpath(fileparts(mfilename('fullpath'))));
cfg = config_glos();

T = load_segments(cfg);
summarize_segments(T, cfg);

if ~isfolder(cfg.interim_dir), mkdir(cfg.interim_dir); end
save(fullfile(cfg.interim_dir, 'segments_raw.mat'), 'T', 'cfg');
writetable(removevars(T, 'signal'), fullfile(cfg.interim_dir, 'segments_qc.csv'));
fprintf('Saved: %s\n', fullfile(cfg.interim_dir, 'segments_raw.mat'));
