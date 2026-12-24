function destination = fig2(varargin)
% FIG2 Sec. 3.4. Relative mean F versus N_s at beta_mu = 0.25.
% Experiment and saved arrays are defined in matlab/experiments/simulate_sensitivity.m.
% fig2 uses 1000 channels per configuration. fig2(n) uses n channels.
% F1_F2_M*.mat also supplies Figure 1.
narginchk(0,1);
destination = simulate('fig2', varargin{:});
end
