function [Hhat, metadata] = channel_estimate(H, epsilon, parameters, stream)
% CHANNEL_ESTIMATE Figure 7, Sec. 4.5.
% Hhat = H + sqrt(epsilon)*E, with ||E||_F = ||H||_F.
% epsilon is the squared relative error. The metadata store its square root.

if nargin < 4 || isempty(stream)
    error('channel_estimate:StreamRequired', ...
        'Pass a RandStream to retain reproducibility.');
end
if epsilon < 0
    error('channel_estimate:InvalidLevel', ...
        'The nonnegative epsilon is the squared relative error amplitude.');
end
E = (randn(stream, size(H)) + 1i * randn(stream, size(H))) / sqrt(2);
E = E * norm(H, 'fro') / max(norm(E, 'fro'), eps);
Hhat = H + sqrt(epsilon) * E;
metadata = struct('model', 'additive_normalized_complex_gaussian', ...
    'relativeErrorAmplitude', sqrt(epsilon), ...
    'realizedRelativeError', norm(Hhat - H, 'fro') / max(norm(H, 'fro'), eps));
if nargin >= 3 && ~isempty(parameters)
    metadata.parameters = parameters;
end
end
