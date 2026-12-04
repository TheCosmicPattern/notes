function [s_shrunk, diag_info] = nordic_rectangular_bbp_shrink(s, M, N, sigma)
% NORDIC_RECTANGULAR_BBP_SHRINK  Closed-form Frobenius-optimal singular-value
%   shrinkage for rectangular (M x N) Casorati fMRI patch matrices.
%
%   [s_shrunk, diag_info] = nordic_rectangular_bbp_shrink(s, M, N, sigma)
%
%   Replaces hard Marchenko-Pastur cutoff `s(s < lambda_plus) = 0` (which
%   leaves surviving singular values noise-inflated above lambda_plus and
%   introduces a discontinuous jump linked to single-voxel regression-to-zero
%   slope bias on 7T VASO data) and removes the square-matrix (M == N) bias
%   `+lambda_minus^2 * (y^2 - lambda_plus^2) / y^2`.
%
%   Exact Rectangular BBP / Gavish-Donoho Identity:
%     For a rectangular M x N patch with noise std `sigma` and Marchenko-Pastur
%     bulk edges:
%       lambda_plus  = sigma * (sqrt(M) + sqrt(N))
%       lambda_minus = sigma * abs(sqrt(M) - sqrt(N))
%     combining the Baik-Ben Arous-Peche (2005) / Benaych-Georges-Nadakuditi
%     (2012) spike inversion `theta_spike(y)` with the singular-vector cosine
%     overlaps `c_U(y)` and `c_V(y)` cancels the inner radical identically:
%
%       eta_GD(y) = theta_spike(y) * c_U(y) * c_V(y)
%                 = sqrt((y^2 - lambda_plus^2) * (y^2 - lambda_minus^2)) / y
%                 for y > lambda_plus, and 0 for y <= lambda_plus.
%
%   Inputs:
%     s     : vector of observed singular values of the M x N Casorati patch
%     M, N  : patch dimensions (e.g., M = voxels in local 3D patch, N = frames)
%     sigma : estimated noise standard deviation (g-factor normalized if applicable)
%
%   Outputs:
%     s_shrunk  : shrunk singular values (same size as s), continuous at lambda_plus
%     diag_info : struct with lambda_plus, lambda_minus, kept_count, and exact
%                 max square-matrix bias removed relative to setting lambda_minus = 0
%
%   Compatible with both MATLAB and GNU Octave.
%
%   Example:
%     >> s = [80, 38, 25, 10];
%     >> [s_shrunk, info] = nordic_rectangular_bbp_shrink(s, 512, 48, 1.0);
%
%   References:
%     - Moeller et al. (2021), NeuroImage 226, 117539 (NORDIC)
%     - Knudsen et al. (2023), NeuroImage 277, 120235 (7T VASO slope bias)
%     - Gavish & Donoho (2017), IEEE Trans. Info. Theory 63(4), 2137-2152 (Eq. 7)
%     - Benaych-Georges & Nadakuditi (2012), J. Multivariate Anal. 111, 120-135
%
%   License: Apache-2.0

    if nargin < 4
        error('nordic_rectangular_bbp_shrink:NotEnoughInputs', ...
              'Requires 4 inputs: (s, M, N, sigma).');
    end
    if ~isnumeric(s) || ~isreal(s) || any(s(:) < 0)
        error('nordic_rectangular_bbp_shrink:InvalidSingularValues', ...
              's must be a real, non-negative numeric vector.');
    end
    if ~isscalar(M) || M <= 0 || floor(M) ~= M || ...
       ~isscalar(N) || N <= 0 || floor(N) ~= N
        error('nordic_rectangular_bbp_shrink:InvalidDimensions', ...
              'M and N must be positive integers.');
    end
    if ~isscalar(sigma) || ~isreal(sigma) || sigma < 0
        error('nordic_rectangular_bbp_shrink:InvalidSigma', ...
              'sigma must be a real, non-negative scalar.');
    end

    rootM = sqrt(double(M));
    rootN = sqrt(double(N));
    lambda_plus  = double(sigma) * (rootM + rootN);
    lambda_minus = double(sigma) * abs(rootM - rootN);

    lp2 = lambda_plus^2;
    lm2 = lambda_minus^2;

    s_dbl = double(s);
    s_shrunk = zeros(size(s_dbl));
    above = s_dbl > lambda_plus;

    if any(above)
        y = s_dbl(above);
        y2 = y .^ 2;
        % Exact Frobenius-optimal rectangular shrinker (continuous at y = lambda_plus):
        disc = max(0.0, (y2 - lp2) .* (y2 - lm2));
        s_shrunk(above) = sqrt(disc) ./ y;

        % Diagnostic: exact squared bias that a square-matrix (lambda_minus = 0)
        % approximation would add on these surviving spikes:
        sq_bias_terms = (lm2 .* (y2 - lp2)) ./ y2;
        max_sq_bias = max(sq_bias_terms);
    else
        max_sq_bias = 0.0;
    end

    if nargout > 1
        diag_info = struct( ...
            'lambda_plus', lambda_plus, ...
            'lambda_minus', lambda_minus, ...
            'aspect_ratio', min(M, N) / max(M, N), ...
            'kept_count', sum(above), ...
            'max_square_bias_removed_sq', max_sq_bias ...
        );
    end
end
