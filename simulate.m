function destination = simulate(target, n, session)
% SIMULATE Run an R3 experiment by figure, table or study name.
% simulate('fig3') or simulate('F3', 1), simulate('tab8', 100, 2).
% Numbered targets default to the article sample size. With no arguments
% run a one-channel check without CVX. Use -singleCompThread for timings.
% See the experiment functions in matlab/experiments/ for equations and array axes.
% Runs write to runs/<target>_<timestamp> and leave the input data intact.

% Resolve article identifiers before allocating a run directory.
if nargin < 1, target = 'smoke'; end
target = convertStringsToChars(target);
validateattributes(target,{'char'},{'row', 'nonempty'});
target = lower(strtrim(target));
study = target;
defaultN = 1;
switch target
    case {'fig1', 'f1', 'fig2', 'f2'}
        study = 'sensitivity'; defaultN = 1000;
    case {'fig3', 'f3'}
        study = 'gain'; defaultN = 1000;
    case {'fig4', 'f4', 'fig5', 'f5', 'fig6', 'f6'}
        study = 'rates'; defaultN = 1000;
    case {'fig7', 'f7'}
        study = 'csit'; defaultN = 1000;
    case {'tab1', 't1', 'tab3', 't3'}
        study = 'continuation'; defaultN = 100;
    case {'tab6', 't6'}
        study = 'sdr'; defaultN = 1000;
    case {'tab7', 't7', 'tab8', 't8'}
        study = 'timing'; defaultN = 100;
    case {'tab2', 't2', 'tab4', 't4', 'tab5', 't5'}
        error('R3:StaticTable', 'Table %s contains no simulation results and is excluded from the build.', target(end));
end
if nargin < 2, n = defaultN; end
if nargin < 3, session = 1; end
limit = 1000;
if defaultN == 100, limit = 100; end
validateattributes(n,{'numeric'},{'scalar', 'integer', 'positive', '<=', limit});
validateattributes(session,{'numeric'},{'scalar', 'integer', '>=', 1, '<=', 3});

% Restore the caller's path and random stream even if a solver fails.
root = fileparts(mfilename('fullpath')); data = fullfile(root, 'data');
oldpath = path; oldrng = rng; guard = onCleanup(@()restore(oldpath, oldrng));
addpath(genpath(fullfile(root, 'matlab')));
cfg = simulation_config(); cfg.softmin.collectHistory = false;
methods = {'softmin', 'lpa_sd', 'tuaa', 'mbf', 'svd'};

% Shared experiments produce the full set of paired outputs in one run.
studies = {'continuation', 'sensitivity', 'gain', 'rates', 'csit', 'timing', 'sdr'};
if strcmp(study, 'smoke')
    studies = studies(1:6); n = 1;
elseif ~strcmp(study, 'all')
    assert(ismember(study, studies), 'R3:UnknownTarget', 'Unknown target "%s". Use fig1 to fig7 or tab1, tab3, tab6, tab7, tab8.', target);
    studies = {study};
end
if ismember('sdr', studies), assert(exist('cvx_begin', 'file')==2, 'Run cvx_setup first, or select a non-SDR study.'); end
if ismember('timing', studies), assert(maxNumCompThreads==1, 'Use matlab -singleCompThread for timing.'); end

destination = fullfile(root, 'runs',[target '_' char(datetime('now', 'Format', 'yyyyMMdd_HHmmss_SSS'))]);
assert(~isfolder(destination)); mkdir(destination); disp(destination)
save(fullfile(destination, 'settings.mat'), 'cfg', 'target', 'study', 'n', 'session', 'methods')
for t = studies
    fprintf('Starting %s\n', t{1});
    switch t{1}
        case 'continuation'
            simulate_continuation(data, destination, cfg.softmin, min(n, 100))
        case 'sensitivity'
            simulate_sensitivity(destination, n)
        case 'gain'
            simulate_gain(data, destination, n, cfg)
        case 'rates'
            simulate_rates(data, destination, n, methods)
        case 'csit'
            simulate_csit(data, destination, n)
        case 'timing'
            simulate_runtime(data, destination, cfg, min(n, 100), session)
        case 'sdr'
            simulate_sdr(destination, n)
    end
end
disp('Completed')
end

function restore(p, r)
path(p); rng(r)
end
