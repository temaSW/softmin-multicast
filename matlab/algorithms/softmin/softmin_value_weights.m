function [fMu, wMu] = softmin_value_weights(gk, mu)
% SOFTMIN_VALUE_WEIGHTS Evaluate f_mu and the K user weights for mu > 0.
% Eq. (12). Subtracting g_min leaves one exponent equal to zero and
% every other exponent nonpositive, even near the last smoothing stage.
gMin = min(gk);
delta = gk - gMin;
z = exp(-delta / mu);
sumZ = sum(z);
fMu = gMin - mu * log(sumZ);  % Eq. (6), shifted form
wMu = z / sumZ;               % Eq. (11), same shift cancels
end
