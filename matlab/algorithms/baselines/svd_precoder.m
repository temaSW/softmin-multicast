function vc = svd_precoder(H)
% SVD_PRECODER Sec. 4.1. Dominant right singular vector of H.
% This is also the first start for Algorithm 1 and the LPA-SD start.

[~, ~, V] = svd(H, 'econ');
vc        = V(:, 1);
vc        = vc / norm(vc);
end
