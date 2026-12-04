%% RUN_03_FEATURES  Step 3: band HNR features for all segments.
%   Input:   data/interim/segments_raw.mat (run_01_load)
%            data/interim/f0_praat.csv, data/interim/formants_praat.csv (python/extract_praat.py)
%   Output:  data/features/hnr_segments.csv  - one row per segment
%            data/features/hnr_windows.mat   - per-window values (diagnostics)
%
%   Features (18):
%     HNR_b0..HNR_b5   band HNR; b0 = [F0/2, F1), b1 = [F1, F2), b2 = [F2, F3), b3 = [F3, F4),
%                      b4 = [F4, 5 kHz), b5 = [5 kHz, fs/2)
%     HNR_overall      HNR over [F0/2, fs/2)
%     HNR_bX_sub       subtractive: HNR_bX - HNR_overall
%     HNR_bXbY         difference between adjacent bands: HNR_bX - HNR_bY
%   QC columns: n_win, n_voiced, n_win_4formants, f0_median, F1..F4 (band limits), qc
%
%   Features are computed for ALL segments (also excluded patients); exclusion is
%   applied in the statistical analysis after joining with patients.csv.

clear; clc;
addpath(genpath(fileparts(mfilename('fullpath'))));
cfg = config_glos();

S0 = load(fullfile(cfg.interim_dir, 'segments_raw.mat'), 'T');
T  = S0.T;
n  = height(T);
K  = 6;                                       % bands b0..b5

for f = {cfg.f0_praat_file, cfg.formant_praat_file}
    if ~isfile(f{1})
        error('glos:noPraat', 'Missing %s - run python/extract_praat.py first', f{1});
    end
end
PT = readtable(cfg.f0_praat_file, 'TextType', 'string');
FT = readtable(cfg.formant_praat_file, 'TextType', 'string');

HNR  = nan(n, K);   HNRo = nan(n, 1);
Fm   = nan(n, 4);   f0m  = nan(n, 1);
nwin = zeros(n, 1); nvoi = zeros(n, 1); n4f = zeros(n, 1);
qc   = strings(n, 1);
W    = cell(n, 1);

t0 = tic;
for i = 1:n
    m = PT.patient_id == T.patient_id(i) & PT.segment_index == T.segment_index(i);
    if ~any(m)
        error('glos:noTrack', 'No Praat F0 track for %s seg %d', T.patient_id(i), T.segment_index(i));
    end
    f0trk = [PT.t(m), PT.f0(m)];

    m = FT.patient_id == T.patient_id(i) & FT.segment_index == T.segment_index(i);
    if ~any(m)
        error('glos:noFTrack', 'No Praat formant track for %s seg %d', T.patient_id(i), T.segment_index(i));
    end
    fmtrk = [FT.t(m), FT.F1(m), FT.F2(m), FT.F3(m), FT.F4(m)];

    S = extract_segment_hnr(T.signal{i}, T.fs(i), cfg, f0trk, fmtrk);
    HNR(i,:) = S.HNR_band;   HNRo(i) = S.HNR_overall;
    Fm(i,:)  = S.F;          f0m(i)  = S.f0_median;
    nwin(i)  = S.n_win;      nvoi(i) = S.n_voiced;   n4f(i) = S.n_win_4formants;
    qc(i)    = string(S.qc);
    W{i}     = S.win;
    if mod(i, 20) == 0 || i == n
        fprintf('%3d / %d segments (%.0f s)\n', i, n, toc(t0));
    end
end

% --- feature table ---
F = T(:, {'patient_num', 'patient_id', 'segment_index', 'duration_s'});
F.n_win = nwin;  F.n_voiced = nvoi;  F.n_win_4formants = n4f;
F.f0_median = f0m;
for k = 1:4
    F.(sprintf('F%d', k)) = Fm(:, k);
end
F.qc = qc;

for k = 1:K
    F.(sprintf('HNR_b%d', k-1)) = HNR(:, k);
end
F.HNR_overall = HNRo;
for k = 1:K
    F.(sprintf('HNR_b%d_sub', k-1)) = HNR(:, k) - HNRo;
end
for k = 1:K-1
    F.(sprintf('HNR_b%db%d', k-1, k)) = HNR(:, k) - HNR(:, k+1);
end

% --- save ---
if ~isfolder(cfg.features_dir), mkdir(cfg.features_dir); end
writetable(F, fullfile(cfg.features_dir, 'hnr_segments.csv'));
win_meta = T(:, {'patient_id', 'segment_index'});
save(fullfile(cfg.features_dir, 'hnr_windows.mat'), 'W', 'win_meta', 'cfg');

% --- QC summary ---
fprintf('\n=== Feature extraction QC ===\n');
[u, ~, j] = unique(F.qc);
for k = 1:numel(u)
    fprintf('  %-40s %3d segments\n', u(k), sum(j == k));
end
bad = F(F.qc ~= "ok", {'patient_id', 'segment_index', 'n_win', 'n_voiced', 'qc'});
if height(bad) > 0
    fprintf('\nSegments without features:\n');  disp(bad);
end
ok = F.qc == "ok";
fprintf('Voiced windows: median %.0f%% of a segment\n', 100*median(F.n_voiced(ok) ./ F.n_win(ok)));
fprintf('Segment F0 [Hz] (min/median/max): %s\n', mat2str(round([min(f0m) median(f0m,'omitnan') max(f0m)])));
fprintf('Band limits (median F1..F4 over segments) [Hz]: %s\n', mat2str(round(median(Fm(ok,:), 1))));
fprintf('HNR_overall [dB]: median %.1f, range %.1f..%.1f\n', ...
        median(HNRo(ok)), min(HNRo(ok)), max(HNRo(ok)));
fprintf('\nSaved: %s\n', fullfile(cfg.features_dir, 'hnr_segments.csv'));
