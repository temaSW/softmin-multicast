function cfg = simulation_config()
% SIMULATION_CONFIG Parameters for the R3 experiments.
% H has K users and M transmit antennas. The caller selects the methods.
cfg.seed = 20260903;
cfg.MList = [2 4 8 16 32 64];
cfg.KList = [2 4 8 16 32 64];
cfg.channelRealizations = 1000;
% Individual experiments choose the relevant subset of this grid.
cfg.methods = {'lpa_sd'};
cfg.mergeWithExisting = true;
cfg.includeSdr = false;
cfg.sdrMaxDimension = 8;
cfg.saveFileName = 'softmin_vs_lpa_sd_raw.mat';

% Algorithm 1 and Table 4. muTol = mu_min/mu_0, betaMu = beta_mu,
% maxIterations = I_max, numStarts = N_s, alpha0 = alpha_init,
% armijoC = c in Eq. (19), tau = the stopping tolerance on ||grad f_mu||.
cfg.softmin = struct('muTol', 1e-6, 'betaMu', 0.25, 'maxIterations', 50, ...
    'alpha0', 1, 'alphaMin', 1e-9, 'armijoC', 1e-2, 'tau', 1e-7, ...
    'numStarts', 5);
cfg.tuaa = struct('maxIterations', 100);
cfg.lpaSd = struct('delta0', 1, 'deltaMin', 1e-5, 'epsilon', 1e-3, ...
    'tau', 0, 'gamma', 1, 'theta', 0.5, 'maxIterations', 150, ...
    'functionTolerance', 1e-5);
cfg.sdr = struct('Quiet', true, 'NumRandomizations', 200);
end
