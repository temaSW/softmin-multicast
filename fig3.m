function destination = fig3(varargin)
% FIG3 Sec. 4.3. Mean F from Eq. (5), converted to dB.
% Experiment and saved arrays are defined in matlab/experiments/simulate_gain.m.
% fig3 uses 1000 channels per configuration. fig3(n) uses n channels.
% F3_M*_K*.mat stores per-channel gains for five methods.
narginchk(0,1);
destination = simulate('fig3', varargin{:});
end
