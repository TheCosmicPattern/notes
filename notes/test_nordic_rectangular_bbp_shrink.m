% TEST_NORDIC_RECTANGULAR_BBP_SHRINK  Self-test for nordic_rectangular_bbp_shrink.m
%   Verifies exact Frobenius-optimal rectangular BBP shrinkage, continuity at
%   lambda_plus, and square-aspect bias removal against BM-04's exact rational
%   witness (M = 16, N = 9, sigma = 1, theta^2 = 16 -> y^2 = 50, eta^2 = 49/50).
%
%   Compatible with MATLAB and GNU Octave.

function test_nordic_rectangular_bbp_shrink()
    s = [sqrt(50), 7.0, 5.0];
    [s_shrunk, info] = nordic_rectangular_bbp_shrink(s, 16, 9, 1.0);

    assert(abs(info.lambda_plus - 7.0) < 1e-12, 'Expected lambda_plus == 7');
    assert(abs(info.lambda_minus - 1.0) < 1e-12, 'Expected lambda_minus == 1');
    assert(info.kept_count == 1, 'Expected exactly 1 singular value above lambda_plus');

    % Exact rational witness: eta_GD(sqrt(50)) = sqrt(49/50) = 7 / sqrt(50)
    expected_eta = 7.0 / sqrt(50.0);
    assert(abs(s_shrunk(1) - expected_eta) < 1e-12, 'Rectangular BBP shrinkage mismatch');
    assert(s_shrunk(2) == 0.0 && s_shrunk(3) == 0.0, 'Expected continuous zero at/below lambda_plus');

    % Exact square-matrix bias removed: lambda_minus^2 * (y^2 - lambda_plus^2) / y^2 = 1 * (50 - 49) / 50 = 0.02
    assert(abs(info.max_square_bias_removed_sq - 0.02) < 1e-12, 'Square bias diagnostic mismatch');

    % Aspect-ratio invariance check at 512 x 48
    [~, info_vaso] = nordic_rectangular_bbp_shrink([80.0, 10.0], 512, 48, 1.0);
    expected_ratio = sqrt(48 / 512);
    assert(abs(sqrt(info_vaso.aspect_ratio) - expected_ratio) < 1e-12, 'Aspect ratio mismatch');

    fprintf('test_nordic_rectangular_bbp_shrink: PASS (eta=%.6f, sq_bias=%.4f)\n', ...
            s_shrunk(1), info.max_square_bias_removed_sq);
end
