function report = validate_stationary_moments()
%VALIDATE_STATIONARY_MOMENTS Compare formulas with numerical quadrature.

    a = 0.63;
    kappa = 1.18;
    gamma = 0.72;
    lambda_bar = 1.11;

    mom = stationary_moments(a, kappa, gamma, lambda_bar);
    f = @(x) stationary_pdf(x, a, kappa, gamma, lambda_bar);

    mass_neg = integral(f, -Inf, 0, 'AbsTol', 1e-12, 'RelTol', 1e-10);
    mass_pos = integral(f, 0, Inf, 'AbsTol', 1e-12, 'RelTol', 1e-10);
    e_pos_num = integral(@(x) x.*f(x), 0, Inf, ...
                         'AbsTol', 1e-12, 'RelTol', 1e-10);
    e_neg_num = integral(@(x) (-x).*f(x), -Inf, 0, ...
                         'AbsTol', 1e-12, 'RelTol', 1e-10);

    report = struct();
    report.total_mass = mass_neg+mass_pos;
    report.mass_error = abs(report.total_mass-1);
    report.positive_moment_formula = mom.expected_positive;
    report.positive_moment_quadrature = e_pos_num;
    report.positive_moment_error = abs(mom.expected_positive-e_pos_num);
    report.negative_moment_formula = mom.expected_negative;
    report.negative_moment_quadrature = e_neg_num;
    report.negative_moment_error = abs(mom.expected_negative-e_neg_num);

    fprintf('Stationary-density validation\n');
    fprintf('  total mass error       : %.3e\n', report.mass_error);
    fprintf('  positive moment error  : %.3e\n', report.positive_moment_error);
    fprintf('  negative moment error  : %.3e\n', report.negative_moment_error);

    assert(report.mass_error < 1e-8, 'Stationary density did not integrate to one.');
    assert(report.positive_moment_error < 1e-8, 'Positive moment validation failed.');
    assert(report.negative_moment_error < 1e-8, 'Negative moment validation failed.');
end
