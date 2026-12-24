function destination = tab6(varargin)
% TAB6 Sec. 4.2. SDR bound for Eq. (5), feasible Softmin gain and RI.
% Experiment and saved arrays are defined in matlab/experiments/simulate_sdr.m.
% tab6 uses 1000 channels per configuration. tab6(n) uses n channels.
% Requires CVX with an SDP solver. Saves T6.mat.
narginchk(0,1);
destination = simulate('tab6', varargin{:});
end
