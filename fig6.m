function destination = fig6(varargin)
% FIG6 Sec. 4.4. ECDF of R at 20 dB after solving Eq. (4).
% Experiment and saved arrays are defined in matlab/experiments/simulate_rates.m.
% fig6 uses 1000 channels per configuration. fig6(n) uses n channels.
% F4_F6_M*.mat also supplies Figures 4 and 5.
narginchk(0,1);
destination = simulate('fig6', varargin{:});
end
