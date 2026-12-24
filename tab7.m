function destination = tab7(varargin)
% TAB7 Sec. 4.3. Mean F and elapsed time by N_s/S/I_max.
% Experiment and saved arrays are defined in matlab/experiments/simulate_runtime.m.
% tab7 uses 100 channels per configuration. tab7(n) uses n channels.
% Also measures Table 8. Start MATLAB with -singleCompThread.
% tab7(n,session) selects session 1 (default), 2 or 3.
narginchk(0,2);
destination = simulate('tab7', varargin{:});
end
