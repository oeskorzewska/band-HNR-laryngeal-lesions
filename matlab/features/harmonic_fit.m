function [H, fh, v, dof_corr] = harmonic_fit(x, fs, f0, fmax)
%HARMONIC_FIT  Least-squares harmonic model
%     x(t) = sum_p [ a_p cos(2 pi p f0 t) + b_p sin(2 pi p f0 t) ] + v(t)
%   for harmonics p*f0 <= fmax (time centred in the window).
%   H  - power of the p-th harmonic, H_p = (a_p^2 + b_p^2)/2
%   fh - harmonic frequencies [Hz]
%   v  - residual (noise)
%   dof_corr - N/(N-2P): fitting 2P parameters removes 2P degrees of freedom from the
%              noise, so the residual power is underestimated by the factor (N-2P)/N.

x = x(:);
N = numel(x);
P = floor(fmax / f0);
P = min(P, floor((N - 1) / 2));               % keep the system overdetermined
fh = f0 * (1:P);
t  = ((0:N-1)' - (N-1)/2) / fs;
ph = 2*pi * t * fh;                            % N x P
A  = [cos(ph), sin(ph)];
c  = A \ x;
H  = (c(1:P).^2 + c(P+1:end).^2) / 2;
H  = H(:);  fh = fh(:);
v  = x - A*c;
dof_corr = N / (N - 2*P);
end
