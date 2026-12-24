function destination = tab8(varargin)
% TAB8 Sec. 4.3. Speedup from Algorithm 2, Eqs. (22)-(25).
% Experiment and saved arrays are defined in matlab/experiments/simulate_runtime.m.
% tab8 uses 100 channels per configuration. tab8(n) uses n channels.
% Also measures Table 7. Start MATLAB with -singleCompThread.
% tab8(n,session) selects session 1 (default), 2 or 3.
narginchk(0,2);
destination = simulate('tab8', varargin{:});
end
