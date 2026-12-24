function destination = fig5(varargin)
% FIG5 Sec. 4.4. Tenth percentile of R after solving Eq. (4).
% Experiment and saved arrays are defined in matlab/experiments/simulate_rates.m.
% fig5 uses 1000 channels per configuration. fig5(n) uses n channels.
% F4_F6_M*.mat also supplies Figures 4 and 6.
narginchk(0,1);
destination = simulate('fig5', varargin{:});
end
