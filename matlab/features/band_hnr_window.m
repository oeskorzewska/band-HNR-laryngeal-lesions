function [Hb, Nb] = band_hnr_window(x, fs, f0, edges, nfft_factor)
%BAND_HNR_WINDOW  Harmonic and noise power in frequency bands for one window.
%   edges - band limits [Hz], ascending, K+1 values -> K bands [e_k, e_k+1).
%   Hb(k) = sum of the powers H_p of the harmonics lying in band k
%   Nb(k) = integral of the one-sided PSD of the residual over band k,
%           corrected for the lost degrees of freedom (dof_corr from harmonic_fit).
%   Both are powers (mean square), so Hb./Nb is dimensionless.

x  = x(:);
N  = numel(x);
K  = numel(edges) - 1;
fmax = min(edges(end), fs/2) - f0/2;          % harmonics up to Nyquist (with a margin)

[H, fh, v, dof_corr] = harmonic_fit(x, fs, f0, fmax);

% residual PSD: one-sided periodogram with a Hann window [power/Hz]
nfft     = 2^nextpow2(nfft_factor * N);
[psd, f] = periodogram(v, hann(N), nfft, fs, 'onesided');
df       = fs / nfft;

Hb = zeros(1, K);
Nb = zeros(1, K);
for k = 1:K
    Hb(k) = sum(H(fh >= edges(k) & fh < edges(k+1)));
    Nb(k) = sum(psd(f >= edges(k) & f < edges(k+1))) * df * dof_corr;
end
end
