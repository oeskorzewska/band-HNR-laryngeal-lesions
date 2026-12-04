function T = load_segments(cfg)
%LOAD_SEGMENTS  Load all /a/ segments listed in input_data/manifest.csv.
%
%   manifest.csv columns: patient_id ("P07"), segment_index (1..3), file (WAV file name in
%   input_data/audio/), duration_s, fs.
%
%   T = LOAD_SEGMENTS(cfg) returns a table with one row per segment:
%     patient_num    - patient number (digits of patient_id)
%     patient_id     - identifier, e.g. "P07"
%     segment_index  - production of /a/ (1..3)
%     file           - full path to the WAV file
%     fs             - sampling rate [Hz]
%     n_samples, duration_s
%     n_channels     - number of channels in the file (multichannel files are averaged to mono)
%     dc_offset      - signal mean before DC removal
%     clip_frac      - fraction of samples with |x| >= cfg.clip_thr (raw signal)
%     peak_abs, rms_dbfs - after DC removal
%     signal         - {column vector}, mono, DC removed, amplitude NOT normalized
%
%   Amplitude is not normalized: HNR is scale-invariant.

mf = cfg.manifest;
if ~isfile(mf)
    error('glos:noManifest', 'Manifest not found: %s', mf);
end

opts = detectImportOptions(mf, 'Delimiter', ',', 'TextType', 'string');
opts = setvartype(opts, {'patient_id', 'file'}, 'string');
M = readtable(mf, opts);
n = height(M);

patient_num = nan(n, 1);
file        = strings(n, 1);
for i = 1:n
    tok = regexp(strtrim(char(M.patient_id(i))), '^P(\d+)$', 'tokens', 'once');
    if isempty(tok)
        error('glos:badId', 'patient_id must look like "P07" (row %d: "%s")', i, M.patient_id(i));
    end
    patient_num(i) = str2double(tok{1});
    file(i) = string(fullfile(cfg.audio_dir, M.file(i)));
end

% --- read audio ---
signal     = cell(n, 1);
fs         = nan(n, 1);
n_samples  = nan(n, 1);
n_channels = nan(n, 1);
dc_offset  = nan(n, 1);
clip_frac  = nan(n, 1);
peak_abs   = nan(n, 1);
rms_dbfs   = nan(n, 1);

for i = 1:n
    if ~isfile(file(i))
        error('glos:noFile', 'File not found: %s', file(i));
    end
    [x, f] = audioread(file(i));
    n_channels(i) = size(x, 2);
    if n_channels(i) > 1
        x = mean(x, 2);
    end
    clip_frac(i) = mean(abs(x) >= cfg.clip_thr);
    dc_offset(i) = mean(x);
    x = x - dc_offset(i);

    peak_abs(i)  = max(abs(x));
    rms_dbfs(i)  = 20*log10(sqrt(mean(x.^2)) + eps);
    fs(i)        = f;
    n_samples(i) = numel(x);
    signal{i}    = x;
end
duration_s = n_samples ./ fs;

patient_id    = compose("P%02d", patient_num);
segment_index = M.segment_index;

T = table(patient_num, patient_id, segment_index, file, fs, n_samples, duration_s, ...
          n_channels, dc_offset, clip_frac, peak_abs, rms_dbfs, signal);
T = sortrows(T, {'patient_num', 'segment_index'});

check_segments(T, M, patient_num, cfg);   % T is sorted, so M is matched by key
end


function check_segments(T, M, pnum_manifest, cfg)
% Errors for problems that break the analysis; warnings for the rest.

% 1) sampling rate
if any(T.fs ~= cfg.fs_expected)
    error('glos:fs', 'Unexpected sampling rate: %s', mat2str(unique(T.fs)'));
end
if any(M.fs ~= cfg.fs_expected)
    warning('glos:fsManifest', 'Manifest lists an unexpected sampling rate.');
end

% 2) duplicated (patient, segment) pairs
key = T.patient_num*10 + T.segment_index;
if numel(unique(key)) ~= height(T)
    error('glos:dup', 'Duplicated (patient, segment) pairs.');
end

% 3) segments numbered 1..k without gaps
[g, pn] = findgroups(T.patient_num);
okSeq = splitapply(@(s) isequal(sort(s(:))', 1:numel(s)), T.segment_index, g);
if ~all(okSeq)
    error('glos:seq', 'Non-consecutive segment numbers for patients: %s', mat2str(pn(~okSeq)'));
end

% 4) durations consistent with the manifest (matched by key, not by order)
keyM = pnum_manifest*10 + M.segment_index;
[~, ia, ib] = intersect(key, keyM);
d = abs(T.duration_s(ia) - M.duration_s(ib));
if any(d > cfg.dur_tol_s)
    bad = T(ia(d > cfg.dur_tol_s), {'patient_id', 'segment_index', 'duration_s'});
    warning('glos:dur', 'Duration differs from the manifest (> %.0f ms) for %d segments.', ...
            1e3*cfg.dur_tol_s, height(bad));
    disp(bad);
end

% 5) counts
if numel(pn) ~= cfg.expected_n_patients || height(T) ~= cfg.expected_n_segments
    warning('glos:counts', 'Patients: %d (expected %d), segments: %d (expected %d).', ...
            numel(pn), cfg.expected_n_patients, height(T), cfg.expected_n_segments);
end

% 6) multichannel files and clipping - information only
if any(T.n_channels > 1)
    warning('glos:stereo', '%d multichannel files averaged to mono.', sum(T.n_channels > 1));
end
if any(T.clip_frac > 0)
    warning('glos:clip', 'Clipping (|x| >= %.3f) in %d segments - see column clip_frac.', ...
            cfg.clip_thr, sum(T.clip_frac > 0));
end
end
