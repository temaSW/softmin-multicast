function records = compare_methods(H, methodNames, cfg, randomSeed)
% COMPARE_METHODS Sec. 4.1. Compare methods on one fixed H.
% Each record stores vc as beamformer and F(vc) from Eq. (5) as minGain.
% The order of methodNames determines the method axis in the MAT files.

if nargin < 4 || isempty(randomSeed)
    randomSeed = [];
end
if ~isempty(randomSeed)
    rng(randomSeed, 'twister');
end
if isstring(methodNames)
    methodNames = cellstr(methodNames);
end

empty = struct('name', '', 'beamformer', [], 'minGain', NaN, ...
    'runtime_s', NaN, 'diagnostics', struct());
records = repmat(empty, numel(methodNames), 1);

for idx = 1:numel(methodNames)
    name = lower(char(methodNames{idx}));
    started = tic;
    switch name
        case 'softmin'
            [vc, diagnostics] = softmin(H, cfg.softmin);
        case 'lpa_sd'
            [vc, diagnostics] = lpa_sd(H, cfg.lpaSd);
        case 'tuaa'
            vc = tuaa(H, cfg.tuaa.maxIterations);
            diagnostics = struct('maxIterations', cfg.tuaa.maxIterations);
        case 'mbf'
            vc = mbf(H);
            diagnostics = struct();
        case 'svd'
            vc = svd_precoder(H);
            diagnostics = struct();
        otherwise
            error('compare_methods:UnknownMethod', ...
                'Unknown multicast method "%s".', name);
    end
    vc = vc(:) / norm(vc);
    records(idx).name = name;
    records(idx).beamformer = vc;
    records(idx).minGain = multicast_min_gain(H, vc);
    records(idx).runtime_s = toc(started);
    records(idx).diagnostics = diagnostics;
end
end
