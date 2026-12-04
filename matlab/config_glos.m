function cfg = config_glos()
%CONFIG_GLOS  Central configuration of the analysis.
%   All paths are relative to the repository root (the folder above matlab/),
%   so the code works regardless of where the repository is stored.

here     = fileparts(mfilename('fullpath'));   % <root>/matlab
cfg.root = fileparts(here);                    % <root>

% --- input data (not included in the repository; format described in README.md) ---
cfg.input_dir     = fullfile(cfg.root, 'input_data');
cfg.audio_dir     = fullfile(cfg.input_dir, 'audio');          % one WAV file per production of /a/
cfg.manifest      = fullfile(cfg.input_dir, 'manifest.csv');   % list of segments
cfg.clinical_file = fullfile(cfg.input_dir, 'clinical.csv');   % one row per patient

% --- outputs ---
cfg.interim_dir  = fullfile(cfg.root, 'data', 'interim');
cfg.features_dir = fullfile(cfg.root, 'data', 'features');
cfg.results_dir  = fullfile(cfg.root, 'results');

% --- dataset-specific sanity checks (warnings only) ---
cfg.fs_expected         = 22050;   % Hz
cfg.expected_n_patients = 88;
cfg.expected_n_segments = 219;
cfg.expected_included   = struct('Benign', 36, 'Dysplasia', 20, 'Cancer', 25);
cfg.dur_tol_s           = 0.002;   % s, tolerance of segment duration vs. manifest
cfg.clip_thr            = 0.999;   % |x| >= threshold counts as clipping

% --- F0 and formant tracks from Praat (python/extract_praat.py) ---
cfg.f0_praat_file         = fullfile(cfg.interim_dir, 'f0_praat.csv');
cfg.formant_praat_file    = fullfile(cfg.interim_dir, 'formants_praat.csv');
cfg.praat_min_voiced_frac = 0.5;   % analysis window is voiced if >= 50% of its Praat frames are voiced
cfg.min_voiced_win        = 3;     % fewer voiced windows -> segment rejected

% --- band HNR ---
cfg.win_s       = 0.050;           % s, non-overlapping analysis windows
cfg.f_high      = 5000;            % Hz, b4 = [F4, f_high), b5 = [f_high, fs/2)
cfg.nfft_factor = 4;               % nfft = 2^nextpow2(4*N) for the residual periodogram

% --- F0 refinement for the harmonic model (refine_f0) ---
cfg.f0_refine_grid  = 0.03;        % grid search +-3% (step 0.2%), harmonics up to fmax1
cfg.f0_refine_fmax1 = 1500;        % Hz
cfg.f0_refine_fine  = 0.003;       % then fminbnd within +-0.3%, harmonics up to fmax2
cfg.f0_refine_fmax2 = 4000;        % Hz
end
