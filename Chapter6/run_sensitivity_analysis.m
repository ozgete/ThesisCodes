function results = run_sensitivity_analysis()
%RUN_SENSITIVITY_ANALYSIS Generate the first thesis sensitivity study.
%
% The operational staffing problem imposes beta_F >= 0 and solves
%
%   inf { beta_F >= 0 : E[Xi^+] <= target }.
%
% The script studies:
%   1. congestion target q;
%   2. heterogeneity width epsilon;
%   3. abandonment rate gamma;
%   4. uncertainty standard deviation sigma_zeta.
%
% CSV files and figures are written to outputs/.

    params = struct();
    params.lambda_bar = 1;
    params.mu_bar = 1;
    params.epsilon = 0.20;
    params.gamma = 1;

    baseline_target = 0.25;
    baseline_zeta = 0;

    op = struct();
    op.beta_lower = 0;
    op.beta_upper = 4;
    op.beta_floor = 0;
    op.beta_ceiling = 20;
    op.tolerance = 1e-10;
    op.solve_mode = 'minimum_feasible';

    unrestricted = op;
    unrestricted.beta_lower = -4;
    unrestricted.beta_floor = -20;
    unrestricted.solve_mode = 'equality';

    package_dir = fileparts(mfilename('fullpath'));
    outdir = fullfile(package_dir, 'outputs');
    if ~exist(outdir, 'dir')
        mkdir(outdir);
    end

    %% Target sensitivity
    target_grid = linspace(0.05, 0.50, 19)';
    n = numel(target_grid);
    beta_tb = zeros(n,1);
    beta_fsf = zeros(n,1);
    beta_tb_eq = zeros(n,1);
    beta_fsf_eq = zeros(n,1);
    boundary_tb = false(n,1);
    boundary_fsf = false(n,1);

    for i = 1:n
        [beta_tb(i), info_tb] = solve_beta_target( ...
            target_grid(i), baseline_zeta, 'TB', params, op);
        [beta_fsf(i), info_fsf] = solve_beta_target( ...
            target_grid(i), baseline_zeta, 'FSF', params, op);
        [beta_tb_eq(i), ~] = solve_beta_target( ...
            target_grid(i), baseline_zeta, 'TB', params, unrestricted);
        [beta_fsf_eq(i), ~] = solve_beta_target( ...
            target_grid(i), baseline_zeta, 'FSF', params, unrestricted);
        boundary_tb(i) = info_tb.boundary_solution;
        boundary_fsf(i) = info_fsf.boundary_solution;
    end

    target_table = table( ...
        target_grid, beta_tb, beta_fsf, beta_tb-beta_fsf, ...
        beta_tb_eq, beta_fsf_eq, beta_tb_eq-beta_fsf_eq, ...
        boundary_tb, boundary_fsf, ...
        'VariableNames', { ...
        'target','beta_TB','beta_FSF','fairness_cost', ...
        'beta_TB_equality','beta_FSF_equality','fairness_cost_equality', ...
        'TB_at_floor','FSF_at_floor'});
    writetable(target_table, fullfile(outdir, 'sensitivity_target.csv'));

    make_two_line_plot(target_grid, beta_tb, beta_fsf, ...
        'Congestion target q', '\beta_F^*', ...
        'Required safety staffing versus target', ...
        fullfile(outdir, 'sensitivity_target_staffing.png'));
    make_one_line_plot(target_grid, beta_tb-beta_fsf, ...
        'Congestion target q', ...
        '\beta_{\rm TB}^*-\beta_{\rm FSF}^*', ...
        'Diffusion-scale staffing gap versus target', ...
        fullfile(outdir, 'sensitivity_target_fairness_cost.png'));

    %% Heterogeneity sensitivity
    epsilon_grid = linspace(0, 0.75, 16)';
    n = numel(epsilon_grid);
    beta_tb = zeros(n,1);
    beta_fsf = zeros(n,1);
    kappa_tb = zeros(n,1);
    kappa_fsf = zeros(n,1);

    for i = 1:n
        p = params;
        p.epsilon = epsilon_grid(i);
        kappa_tb(i) = policy_coefficient('TB', p.mu_bar, p.epsilon);
        kappa_fsf(i) = policy_coefficient('FSF', p.mu_bar, p.epsilon);
        beta_tb(i) = solve_beta_target( ...
            baseline_target, baseline_zeta, 'TB', p, op);
        beta_fsf(i) = solve_beta_target( ...
            baseline_target, baseline_zeta, 'FSF', p, op);
    end

    epsilon_table = table( ...
        epsilon_grid, kappa_tb, kappa_fsf, ...
        beta_tb, beta_fsf, beta_tb-beta_fsf, ...
        'VariableNames', { ...
        'epsilon','kappa_TB','kappa_FSF', ...
        'beta_TB','beta_FSF','fairness_cost'});
    writetable(epsilon_table, fullfile(outdir, 'sensitivity_epsilon.csv'));

    make_two_line_plot(epsilon_grid, beta_tb, beta_fsf, ...
        'Heterogeneity half-width \epsilon', '\beta_F^*', ...
        'Required safety staffing versus heterogeneity', ...
        fullfile(outdir, 'sensitivity_epsilon_staffing.png'));
    make_one_line_plot(epsilon_grid, beta_tb-beta_fsf, ...
        'Heterogeneity half-width \epsilon', ...
        '\beta_{\rm TB}^*-\beta_{\rm FSF}^*', ...
        'Diffusion-scale staffing gap versus heterogeneity', ...
        fullfile(outdir, 'sensitivity_epsilon_fairness_cost.png'));

    %% Abandonment sensitivity
    gamma_grid = linspace(0.10, 2.50, 25)';
    n = numel(gamma_grid);
    beta_tb = zeros(n,1);
    beta_fsf = zeros(n,1);
    zero_beta_eplus_tb = zeros(n,1);
    zero_beta_eplus_fsf = zeros(n,1);

    for i = 1:n
        p = params;
        p.gamma = gamma_grid(i);
        [beta_tb(i), ~] = solve_beta_target( ...
            baseline_target, baseline_zeta, 'TB', p, op);
        [beta_fsf(i), ~] = solve_beta_target( ...
            baseline_target, baseline_zeta, 'FSF', p, op);

        a0 = staffing_drift(0, baseline_zeta, ...
                            p.lambda_bar, p.mu_bar);
        zero_beta_eplus_tb(i) = stationary_moments( ...
            a0, policy_coefficient('TB',p.mu_bar,p.epsilon), ...
            p.gamma,p.lambda_bar).expected_positive;
        zero_beta_eplus_fsf(i) = stationary_moments( ...
            a0, policy_coefficient('FSF',p.mu_bar,p.epsilon), ...
            p.gamma,p.lambda_bar).expected_positive;
    end

    gamma_table = table( ...
        gamma_grid, beta_tb, beta_fsf, beta_tb-beta_fsf, ...
        zero_beta_eplus_tb, zero_beta_eplus_fsf, ...
        'VariableNames', { ...
        'gamma','beta_TB','beta_FSF','fairness_cost', ...
        'Eplus_at_beta0_TB','Eplus_at_beta0_FSF'});
    writetable(gamma_table, fullfile(outdir, 'sensitivity_gamma.csv'));

    make_two_line_plot(gamma_grid, beta_tb, beta_fsf, ...
        'Abandonment rate \gamma', '\beta_F^*', ...
        'Required safety staffing versus abandonment', ...
        fullfile(outdir, 'sensitivity_gamma_staffing.png'));
    make_one_line_plot(gamma_grid, beta_tb-beta_fsf, ...
        'Abandonment rate \gamma', ...
        '\beta_{\rm TB}^*-\beta_{\rm FSF}^*', ...
        'Diffusion-scale staffing gap versus abandonment', ...
        fullfile(outdir, 'sensitivity_gamma_fairness_cost.png'));

    %% Zeta uncertainty sensitivity
    zeta_sd_grid = linspace(0, 0.75, 16)';
    n = numel(zeta_sd_grid);
    expected_adaptive_tb = zeros(n,1);
    expected_adaptive_fsf = zeros(n,1);
    fixed_tb = zeros(n,1);
    fixed_fsf = zeros(n,1);

    for i = 1:n
        [nodes, weights] = normal_quadrature(0, zeta_sd_grid(i), 41);

        known_tb = expected_adaptive_beta_normal( ...
            baseline_target, 'TB', params, 0, zeta_sd_grid(i), op);
        known_fsf = expected_adaptive_beta_normal( ...
            baseline_target, 'FSF', params, 0, zeta_sd_grid(i), op);
        fixed_tb(i) = solve_beta_unknown_zeta( ...
            baseline_target, nodes, weights, 'TB', params, op);
        fixed_fsf(i) = solve_beta_unknown_zeta( ...
            baseline_target, nodes, weights, 'FSF', params, op);
        expected_adaptive_tb(i) = known_tb.expected_beta;
        expected_adaptive_fsf(i) = known_fsf.expected_beta;
    end

    known_fairness_cost = expected_adaptive_tb-expected_adaptive_fsf;
    unknown_fairness_cost = fixed_tb-fixed_fsf;
    adaptive_gap_tb = fixed_tb-expected_adaptive_tb;
    adaptive_gap_fsf = fixed_fsf-expected_adaptive_fsf;

    zeta_table = table( ...
        zeta_sd_grid, expected_adaptive_tb, expected_adaptive_fsf, ...
        fixed_tb, fixed_fsf, ...
        known_fairness_cost, unknown_fairness_cost, ...
        adaptive_gap_tb, adaptive_gap_fsf, ...
        'VariableNames', { ...
        'zeta_sd','expected_adaptive_beta_TB', ...
        'expected_adaptive_beta_FSF','fixed_beta_TB','fixed_beta_FSF', ...
        'fairness_cost_known','fairness_cost_unknown', ...
        'adaptive_gap_TB','adaptive_gap_FSF'});
    writetable(zeta_table, fullfile(outdir, 'sensitivity_zeta_sd.csv'));

    make_two_line_plot(zeta_sd_grid, fixed_tb, fixed_fsf, ...
        'Uncertainty standard deviation \sigma_\zeta', '\bar{\beta}_F^*', ...
        'Fixed staffing under unobserved uncertainty', ...
        fullfile(outdir, 'sensitivity_zeta_fixed_staffing.png'));

    fig = figure('Visible','off');
    plot(zeta_sd_grid, known_fairness_cost, 'LineWidth', 1.5);
    hold on;
    plot(zeta_sd_grid, unknown_fairness_cost, '--', 'LineWidth', 1.5);
    xlabel('Uncertainty standard deviation \sigma_\zeta');
    ylabel('TB--FSF staffing difference');
    title('Staffing gap under observed and unobserved uncertainty');
    legend('Observed \zeta','Unobserved \zeta','Location','best');
    grid on;
    saveas(fig, fullfile(outdir, 'sensitivity_zeta_fairness_cost.png'));
    close(fig);

    fig = figure('Visible','off');
    plot(zeta_sd_grid, adaptive_gap_tb, 'LineWidth', 1.5);
    hold on;
    plot(zeta_sd_grid, adaptive_gap_fsf, '--', 'LineWidth', 1.5);
    xlabel('Uncertainty standard deviation \sigma_\zeta');
    ylabel('Fixed beta - expected adaptive beta');
    title('Adaptive-staffing gap');
    legend('Totally blind','FSF','Location','best');
    grid on;
    saveas(fig, fullfile(outdir, 'sensitivity_zeta_adaptive_gap.png'));
    close(fig);

    results = struct();
    results.parameters = params;
    results.baseline_target = baseline_target;
    results.target = target_table;
    results.epsilon = epsilon_table;
    results.gamma = gamma_table;
    results.zeta_sd = zeta_table;

    fprintf('\nSensitivity analysis completed.\n');
    fprintf('CSV files and figures were written to %s.\n', outdir);
end

function make_two_line_plot(x, y1, y2, xlab, ylab, ttl, filename)
    fig = figure('Visible','off');
    plot(x, y1, 'LineWidth', 1.5);
    hold on;
    plot(x, y2, '--', 'LineWidth', 1.5);
    xlabel(xlab);
    ylabel(ylab);
    title(ttl);
    legend('Totally blind','FSF','Location','best');
    grid on;
    saveas(fig, filename);
    close(fig);
end

function make_one_line_plot(x, y, xlab, ylab, ttl, filename)
    fig = figure('Visible','off');
    plot(x, y, 'LineWidth', 1.5);
    xlabel(xlab);
    ylabel(ylab);
    title(ttl);
    grid on;
    saveas(fig, filename);
    close(fig);
end
