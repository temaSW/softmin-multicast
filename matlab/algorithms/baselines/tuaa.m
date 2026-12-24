function vc = tuaa(H, Imax)
% TUAA Two-user approximation baseline, Sec. 4.1.
% Start once per user. Columns of Hh are the conjugate-transposed rows
% of the K-by-M channel. The weights below are TUAA user coefficients.
[K, M] = size(H);
Hh = H';
candidates = complex(zeros(M, K));
minAmplitude = zeros(1, K);
for s = 1:K
    vc = Hh(:,s);
    vc = vc / norm(vc);
    weights = zeros(K, 1);
    weights(s) = 1;

    for iteration = 1:Imax
        % Pair the weakest user with the aggregate of all other users.
        gk = zeros(K, 1);
        for k = 1:K
            gk(k) = abs(Hh(:,k)' * vc)^2;
        end
        [~, weakest] = min(gk);
        U = zeros(M);
        for k = 1:K
            if k ~= weakest
                U = U + weights(k) * (Hh(:,k) * Hh(:,k)');
            end
        end
        scale = 1 / sqrt((1 - weights(weakest)) * (vc' * U * vc));
        aggregate = scale * (U * vc);
        [pairWeights, ~, vcNext] = tuaa_two_user(Hh(:,weakest), aggregate);

        % Preserve relative weights within the aggregate.
        for k = 1:K
            if k ~= weakest
                weights(k) = weights(k) * ((1 - pairWeights(1)) / (1 - weights(weakest)));
            end
        end
        weights(weakest) = pairWeights(1);
        vc = vcNext;
    end
    candidates(:,s) = vc ./ norm(vc);
    minAmplitude(s) = min(abs(Hh' * candidates(:,s)));
end
% Squaring the nonnegative minimum amplitude preserves the Eq. (5) ranking.
[~, best] = max(minAmplitude);
vc = candidates(:,best) ./ norm(candidates(:,best));
end

function [mu_opt, kappa_opt, p_opt] = tuaa_two_user(h1, h2)
% TUAA_TWO_USER Two-channel subproblem of the TUAA baseline in Sec. 4.1.
a11     = h1' * h1;
a22     = h2' * h2;
a12     = h1' * h2;
abs_a12 = abs(a12);

% Relative weights of the two channels.
mu1    = (a22 - abs_a12) / (a11 + a22 - 2 * abs_a12);
mu2    = 1 - mu1;
mu_opt = [mu1; mu2];

% Minimum gain for the two-channel subproblem.
kappa_opt = (a11 * a22 - abs_a12^2) / (a11 + a22 - 2 * abs_a12);

% Align the channel phases before normalizing the common precoder.
theta = angle(a12);
p_opt = mu1 * h1 + mu2 * h2 * exp(-1i * theta);
p_opt = p_opt / norm(p_opt);
end
