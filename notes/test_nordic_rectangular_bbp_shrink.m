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

    % Embed the two unit singular directions in their common active plane.
    % Compute loss and gain from the matrices, including both directions.
    truth = [4, 0; 0, 0];
    direction = [sqrt(7/32); sqrt(25/32)] * [sqrt(7/25), sqrt(18/25)];
    hard = s(1) * direction;
    shrunk = s_shrunk(1) * direction;
    assert(abs(norm(hard - truth, 'fro')^2 - 52) < 1e-12);
    assert(abs(norm(shrunk - truth, 'fro')^2 - 751/50) < 1e-12);
    assert(abs(dot(hard(:), truth(:)) / dot(truth(:), truth(:)) - 7/16) < 1e-12);
    assert(abs(dot(shrunk(:), truth(:)) / dot(truth(:), truth(:)) - 49/800) < 1e-12);
    assert(abs(dot(truth(:), shrunk(:)) / dot(shrunk(:), shrunk(:)) - 1) < 1e-12);

    % At the adjacent floating-point inputs, the relative error matters even
    % though the surviving amplitude is small. For y = 7 + h, y^2 - 49
    % equals h*(14+h) and y^2 - 1 equals 48 + h*(14+h).
    h = eps(7);
    [edge, edge_info] = nordic_rectangular_bbp_shrink([7-h, 7, 7+h], 16, 9, 1);
    gap = h * (14 + h);
    expected_edge = sqrt(gap * (48 + gap)) / (7 + h);
    assert(isequal(edge(1:2), [0, 0]) && edge_info.kept_count == 1);
    assert(abs(edge(3) - expected_edge) <= 8 * eps(expected_edge), ...
           'Lost precision one floating-point step above the upper edge');

    % Exact square-matrix bias removed: lambda_minus^2 * (y^2 - lambda_plus^2) / y^2 = 1 * (50 - 49) / 50 = 0.02
    assert(abs(info.max_square_bias_removed_sq - 0.02) < 1e-12, 'Square bias diagnostic mismatch');

    % Changing the unit of amplitude scales the result by the same factor
    % and the squared bias by its square, with the same surviving entries.
    for scale = [1e-100, 1e100]
        [rescaled, scaled_info] = nordic_rectangular_bbp_shrink(scale * s, 16, 9, scale);
        assert(max(abs(rescaled / scale - [expected_eta, 0, 0])) < 1e-12);
        assert(scaled_info.kept_count == 1);
        assert(abs(scaled_info.max_square_bias_removed_sq / scale^2 - 0.02) < 1e-12);
    end
    noise_free = [realmin; 1; realmax];
    assert(isequal(nordic_rectangular_bbp_shrink(noise_free, 16, 9, 0), noise_free));

    % A missing measurement must not be reported as a measured value below threshold.
    [empty_values, empty_info] = nordic_rectangular_bbp_shrink([], 16, 9, 1);
    assert(isempty(empty_values) && isequal(empty_info.kept_count, 0));
    [~, integer_dims] = nordic_rectangular_bbp_shrink(s, uint16(16), uint16(9), 1);
    assert(isequal(integer_dims.aspect_ratio, 9 / 16));
    assert_rejected({[8, NaN], 16, 9, 1}, 'InvalidSingularValues');
    assert_rejected({Inf, 16, 9, 1}, 'InvalidSingularValues');
    assert_rejected({ones(2), 16, 9, 1}, 'InvalidSingularValues');
    assert_rejected({8, Inf, 9, 1}, 'InvalidDimensions');
    assert_rejected({8, 16, '9', 1}, 'InvalidDimensions');
    assert_rejected({8, 16, 9, NaN}, 'InvalidSigma');

    % Aspect-ratio invariance check at 512 x 48
    [~, info_vaso] = nordic_rectangular_bbp_shrink([80.0, 10.0], 512, 48, 1.0);
    expected_ratio = sqrt(48 / 512);
    assert(abs(sqrt(info_vaso.aspect_ratio) - expected_ratio) < 1e-12, 'Aspect ratio mismatch');

    fprintf('test_nordic_rectangular_bbp_shrink: PASS (eta=%.6f, sq_bias=%.4f)\n', ...
            s_shrunk(1), info.max_square_bias_removed_sq);
end

function assert_rejected(inputs, reason)
    try
        nordic_rectangular_bbp_shrink(inputs{:});
    catch err
        assert(strcmp(err.identifier, ['nordic_rectangular_bbp_shrink:', reason]));
        return
    end
    error('Expected rejection: %s', reason);
end
