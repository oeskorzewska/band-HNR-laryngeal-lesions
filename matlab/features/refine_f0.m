function f0 = refine_f0(x, fs, f0, cfg)
%REFINE_F0  Refine F0 for the harmonic model by minimizing the residual energy.
%   An F0 error of 0.5 Hz shifts the 40th harmonic by 20 Hz and leaks its energy into
%   the residual, which artificially lowers HNR in the high bands.
%   Stage 1: grid search within +-cfg.f0_refine_grid (step 0.2%), harmonics <= fmax1.
%   Stage 2: fminbnd within +-cfg.f0_refine_fine, harmonics <= fmax2.

x = x(:);
E = @(f, fmax) resid_energy(x, fs, f, fmax);

grid = f0 * (1 + (-cfg.f0_refine_grid : 0.002 : cfg.f0_refine_grid));
e = arrayfun(@(f) E(f, cfg.f0_refine_fmax1), grid);
[~, i] = min(e);
f1 = grid(i);

lo = f1 * (1 - cfg.f0_refine_fine);
hi = f1 * (1 + cfg.f0_refine_fine);
f0 = fminbnd(@(f) E(f, cfg.f0_refine_fmax2), lo, hi, optimset('TolX', 1e-3, 'Display', 'off'));
end

function e = resid_energy(x, fs, f, fmax)
[~, ~, v] = harmonic_fit(x, fs, f, fmax);
e = sum(v.^2);
end
