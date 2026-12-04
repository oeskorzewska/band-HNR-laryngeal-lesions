function summarize_segments(T, cfg)
%SUMMARIZE_SEGMENTS  Print a short summary of the loaded segments.

pn   = unique(T.patient_num);
nseg = groupcounts(T.patient_num);
nwin = floor(T.duration_s / cfg.win_s);

fprintf('\n=== Data: %s ===\n', cfg.audio_dir);
fprintf('Patients: %d | segments: %d | fs: %s Hz\n', numel(pn), height(T), ...
        mat2str(unique(T.fs)'));
fprintf('Segments per patient: 2 -> %d patients, 3 -> %d patients\n', ...
        sum(nseg == 2), sum(nseg == 3));

missing = setdiff(1:max(pn), pn);
if ~isempty(missing)
    fprintf('Missing patient numbers: %s\n', mat2str(missing));
end

fprintf('Duration [s]: min %.3f | median %.3f | max %.3f\n', ...
        min(T.duration_s), median(T.duration_s), max(T.duration_s));
fprintf('Full %.0f ms windows: min %d | median %d | max %d\n', ...
        1e3*cfg.win_s, min(nwin), median(nwin), max(nwin));
fprintf('RMS [dBFS]: min %.1f | median %.1f | max %.1f\n', ...
        min(T.rms_dbfs), median(T.rms_dbfs), max(T.rms_dbfs));
fprintf('Segments with clipping: %d\n\n', sum(T.clip_frac > 0));
end
