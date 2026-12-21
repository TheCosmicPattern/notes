function [s_shrunk, diag_info] = nordic_rectangular_bbp_shrink(s, M, N, sigma)
% NORDIC_RECTANGULAR_BBP_SHRINK  Closed-form Frobenius-optimal singular-value
%   shrinkage for rectangular (M x N) Casorati fMRI patch matrices.
%
%   [s_shrunk, diag_info] = nordic_rectangular_bbp_shrink(s, M, N, sigma)
%
%   Replaces hard Marchenko-Pastur cutoff `s(s < lambda_plus) = 0` (which
%   keeps the observed amplitude above the threshold). Minimizing asymptotic
%   Frobenius loss does not guarantee unbiased single-voxel regression slopes.
%   The rectangular formula removes the square-matrix (M == N) bias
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
%   For a single true amplitude theta and positive unit-direction overlap c,
%   the loss at amplitude a is (a-theta*c)^2 + theta^2*(1-c^2).
%   At a=theta*c, truth on estimate has slope 1 but estimate on truth
%   has slope c^2. Unit slope in the latter regression requires theta/c.
%   In the 16-by-9 example below, the model has theta = 4 and
%   c^2 = 49/800 at y = sqrt(50). Shrinking y to 7/sqrt(50)
%   lowers squared loss from 52 to 751/50 and lowers the component
%   along the truth, relative to theta, from 7/16 to 49/800.
%   These through-origin slopes require a nonzero predictor. Measuring
%   either slope on data also requires a reference signal.
%
%   Inputs:
%     s     : vector of observed singular values of the M x N Casorati patch
%     M, N  : patch dimensions (e.g., M = voxels in local 3D patch, N = frames)
%     sigma : noise RMS per centered matrix entry. For equal independent
%             real and imaginary noise of SD s0, complex RMS is sqrt(2)*s0.
%             The formula assumes white noise. Magnitude processing and
%             spatial correlation require a separate noise assessment.
%
%   Outputs:
%     s_shrunk  : shrunk singular values (same size as s), continuous at lambda_plus
%     diag_info : struct with lambda_plus, lambda_minus, kept_count, and exact
%                 max square-matrix bias removed relative to setting lambda_minus = 0
%
%   Compatible with both MATLAB and GNU Octave.
%
%   Example:
%     >> eta = nordic_rectangular_bbp_shrink(sqrt(50), 16, 9, 1);
%     >> s = [80, 38, 25, 10];
%     >> [s_shrunk, info] = nordic_rectangular_bbp_shrink(s, 512, 48, 1.0);
%
%   References:
%     - Moeller et al. (2021), NeuroImage 226, 117539 (NORDIC)
%     - Knudsen et al. (2025), NORDIC denoising on VASO data,
%       Frontiers in Neuroscience, doi:10.3389/fnins.2024.1499762
%     - Gavish & Donoho (2017), IEEE Trans. Info. Theory 63(4), 2137-2152 (Eq. 7)
%     - Benaych-Georges & Nadakuditi (2012), J. Multivariate Anal. 111, 120-135
%
%   License: Apache-2.0

    if nargin < 4
        error('nordic_rectangular_bbp_shrink:NotEnoughInputs', ...
              'Requires 4 inputs: (s, M, N, sigma).');
    end
    if ~isnumeric(s) || ~isreal(s) || (~isempty(s) && ~isvector(s)) || ...
       any(~isfinite(s(:))) || any(s(:) < 0)
        error('nordic_rectangular_bbp_shrink:InvalidSingularValues', ...
              's must contain a vector of finite, non-negative singular values.');
    end
    if ~isnumeric(M) || ~isreal(M) || ~isscalar(M) || ~isfinite(M) || M <= 0 || floor(M) ~= M || ...
       ~isnumeric(N) || ~isreal(N) || ~isscalar(N) || ~isfinite(N) || N <= 0 || floor(N) ~= N
        error('nordic_rectangular_bbp_shrink:InvalidDimensions', ...
              'M and N must be positive integers.');
    end
    if ~isnumeric(sigma) || ~isscalar(sigma) || ~isreal(sigma) || ~isfinite(sigma) || sigma < 0
        error('nordic_rectangular_bbp_shrink:InvalidSigma', ...
              'sigma must be a finite, non-negative real scalar.');
    end

    M = double(M);
    N = double(N);
    rootM = sqrt(M);
    rootN = sqrt(N);
    lambda_plus  = double(sigma) * (rootM + rootN);
    lambda_minus = double(sigma) * abs(rootM - rootN);

    s_dbl = double(s);
    s_shrunk = zeros(size(s_dbl));
    above = s_dbl > lambda_plus;

    if any(above)
        y = s_dbl(above);
        % Factor each 1-(edge/y)^2 before multiplying. Subtract the
        % edge before division to retain small gaps at the threshold.
        upper_factor = ((y - lambda_plus) ./ y) .* (1 + lambda_plus ./ y);
        lower_factor = ((y - lambda_minus) ./ y) .* (1 + lambda_minus ./ y);
        s_shrunk(above) = y .* sqrt(min(1, upper_factor .* lower_factor));

        % Diagnostic: exact squared bias that a square-matrix (lambda_minus = 0)
        % approximation would add on these surviving spikes:
        sq_bias_terms = (lambda_minus .* sqrt(upper_factor)) .^ 2;
        max_sq_bias = max(sq_bias_terms);
    else
        max_sq_bias = 0.0;
    end

    if nargout > 1
        diag_info = struct( ...
            'lambda_plus', lambda_plus, ...
            'lambda_minus', lambda_minus, ...
            'aspect_ratio', min(M, N) / max(M, N), ...
            'kept_count', nnz(above), ...
            'max_square_bias_removed_sq', max_sq_bias ...
        );
    end
end
