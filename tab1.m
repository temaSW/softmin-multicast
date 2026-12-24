function destination = tab1(varargin)
% TAB1 Sec. 3.2. F_j and d_j along the selected run of Algorithm 1.
% Experiment and saved arrays are defined in matlab/experiments/simulate_continuation.m.
% tab1 uses 100 channels per configuration. tab1(n) uses n channels.
% T1_T3_M*.mat also supplies Table 3.
narginchk(0,1);
destination = simulate('tab1', varargin{:});
end
