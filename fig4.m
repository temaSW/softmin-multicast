function destination = fig4(varargin)
% FIG4 Sec. 4.4. Mean R at the power split from Eq. (4).
% Experiment and saved arrays are defined in matlab/experiments/simulate_rates.m.
% fig4 uses 1000 channels per configuration. fig4(n) uses n channels.
% F4_F6_M*.mat also supplies Figures 5 and 6.
narginchk(0,1);
destination = simulate('fig4', varargin{:});
end
