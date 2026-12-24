function destination = fig7(varargin)
% FIG7 Sec. 4.5. Common rate Rc for precoders designed on Hhat.
% Experiment and saved arrays are defined in matlab/experiments/simulate_csit.m.
% fig7 uses 1000 channels per configuration. fig7(n) uses n channels.
% F7_M*.mat stores the paired per-channel common rates.
narginchk(0,1);
destination = simulate('fig7', varargin{:});
end
