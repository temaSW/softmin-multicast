function destination = fig1(varargin)
% FIG1 Sec. 3.4. Mean F from Eq. (5) versus beta_mu at N_s = 5.
% Experiment and saved arrays are defined in matlab/experiments/simulate_sensitivity.m.
% fig1 uses 1000 channels per configuration. fig1(n) uses n channels.
% F1_F2_M*.mat also supplies Figure 2.
narginchk(0,1);
destination = simulate('fig1', varargin{:});
end
