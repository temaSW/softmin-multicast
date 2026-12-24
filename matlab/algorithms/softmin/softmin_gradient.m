function [gradFmu, nablaFmu] = softmin_gradient(H, vc, wMu, Hvc)
% SOFTMIN_GRADIENT Riemannian and Euclidean gradients at unit-norm vc.
% Eq. (10). MATLAB ' denotes the Hermitian transpose.
% Reuse the product already evaluated for the user gains when available.
if nargin < 4, Hvc = H * vc; end
nablaFmu = 2 * (H' * (wMu .* Hvc));

% Eq. (17). For this gradient vc' * nablaFmu = 2 * sum_k w_mu,k g_k
% is real in exact arithmetic. Keep the computed inner product here to
% preserve the arithmetic used for the recorded continuation trajectories.
gradFmu = nablaFmu - (vc' * nablaFmu) * vc;
end
