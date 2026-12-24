function [H, seed] = correlated_channel(M, i, cfg)
% CORRELATED_CHANNEL Sec. 4.1. Pair the true H across Figures 4-7.
% The stream state after drawing G also determines subsequent random starts.
seed = cfg.seed + cfg.channelSeedOffset + 100000*M + i;
rng(seed, 'twister');
Rt = toeplitz(cfg.rho.^(0:M-1));
sqrtRt = sqrtm(Rt);
G = (randn(M) + 1i*randn(M)) / sqrt(2);
H = G * sqrtRt;
end
