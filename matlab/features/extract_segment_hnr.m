function S = extract_segment_hnr(x, fs, cfg, f0track, fmtrack)
%EXTRACT_SEGMENT_HNR  Band HNR for one sustained /a/ segment.
%
%   S = EXTRACT_SEGMENT_HNR(x, fs, cfg, f0track, fmtrack)
%   x        - signal (mono, DC removed)
%   f0track  - Praat F0 track of this segment: [t f0] (s, Hz; NaN = unvoiced frame)
%   fmtrack  - Praat formant track of this segment: [t F1 F2 F3 F4] (s, Hz; NaN = missing)
%
%   1. Non-overlapping windows of cfg.win_s (50 ms); the remainder at the end is dropped.
%   2. A window is voiced if >= cfg.praat_min_voiced_frac of the Praat frames inside it are
%      voiced; its F0 = median F0 of those frames, refined for the harmonic model (refine_f0).
%   3. Band limits: median F1..F4 over all formant frames of the segment (constant within the
%      segment):
%         b0: [F0/2, F1)  b1: [F1, F2)  b2: [F2, F3)  b3: [F3, F4)  b4: [F4, f_high)
%         b5: [f_high, fs/2)
%      The lower limit of b0 is half the F0 of each window (excludes DC and hum).
%   4. In each voiced window: harmonic model + residual periodogram -> harmonic and noise
%      power in each band (band_hnr_window).
%   5. Aggregation over voiced windows: HNR_b = 10*log10( sum_w H_b(w) / sum_w N_b(w) ).
%      HNR_overall is computed in the same way over [F0/2, fs/2).
%
%   S - struct with segment-level values and S.win (per-window matrices, for diagnostics).
%   S.qc = "ok" or the reason why the segment was rejected.

x  = x(:);
Nw = floor(cfg.win_s * fs);
nw = floor(numel(x) / Nw);
K  = 6;                                       % bands b0..b5

S = empty_result(nw, K);
if nw < 1, S.qc = "too short"; return; end

X = reshape(x(1:nw*Nw), Nw, nw);              % one column per window

% --- F0 per window (Praat frames inside the window) ---
f0 = nan(1, nw);  r = zeros(1, nw);           % r = fraction of voiced Praat frames
for i = 1:nw
    t0 = (i-1) * Nw / fs;  t1 = i * Nw / fs;
    fr = f0track(f0track(:,1) >= t0 & f0track(:,1) < t1, 2);
    if isempty(fr), continue; end
    r(i) = mean(~isnan(fr));
    if r(i) >= cfg.praat_min_voiced_frac
        f0(i) = median(fr(~isnan(fr)));
    end
end
v = ~isnan(f0);
S.n_voiced = sum(v);
S.win.r = r;  S.win.voiced = v;
if S.n_voiced < cfg.min_voiced_win
    S.qc = "too few voiced windows";  return
end

% --- F0 refinement ---
for i = find(v)
    f0(i) = refine_f0(X(:,i), fs, f0(i), cfg);
end
S.win.f0 = f0;
S.f0_median = median(f0(v));

% --- formants -> band limits (median over all formant frames of the segment) ---
Fw = fmtrack(:, 2:5);
S.win.F = Fw;
Fm = nan(1, 4);
for k = 1:4
    fk = Fw(~isnan(Fw(:,k)), k);
    if ~isempty(fk), Fm(k) = median(fk); end
end
S.F = Fm;
S.n_win_4formants = sum(all(~isnan(Fw), 2));  % formant frames with all of F1..F4
if any(isnan(Fm)) || any(diff(Fm) <= 0)
    S.qc = "invalid formants";  return
end
if any(diff([Fm, cfg.f_high]) < S.f0_median)  % band narrower than F0 -> no harmonic, HNR = -Inf
    S.qc = "band narrower than F0";  return
end

% --- band HNR ---
Hb = nan(nw, K);  Nb = nan(nw, K);
for i = find(v)
    edges = [f0(i)/2, Fm, cfg.f_high, fs/2];
    [Hb(i,:), Nb(i,:)] = band_hnr_window(X(:,i), fs, f0(i), edges, cfg.nfft_factor);
end
S.win.Hb = Hb;  S.win.Nb = Nb;

% the bands cover [F0/2, fs/2) without gaps, so overall = sum over bands
S.HNR_band    = 10*log10( sum(Hb(v,:), 1) ./ sum(Nb(v,:), 1) );
S.HNR_overall = 10*log10( sum(sum(Hb(v,:))) / sum(sum(Nb(v,:))) );
S.qc = "ok";
end

function S = empty_result(nw, K)
S.n_win = nw;  S.n_voiced = 0;  S.n_win_4formants = 0;
S.f0_median = NaN;  S.F = nan(1, 4);
S.HNR_band = nan(1, K);  S.HNR_overall = NaN;
S.qc = "";
S.win = struct('r', [], 'voiced', [], 'f0', [], 'F', [], 'Hb', [], 'Nb', []);
end
