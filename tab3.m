function destination = tab3(varargin)
% TAB3 Sec. 3.4. Mean loss in F at fixed mu and matched work.
% Experiment and saved arrays are defined in matlab/experiments/simulate_continuation.m.
% tab3 uses 100 channels per configuration. tab3(n) uses n channels.
% T1_T3_M*.mat also supplies Table 1.
narginchk(0,1);
destination = simulate('tab3', varargin{:});
end
