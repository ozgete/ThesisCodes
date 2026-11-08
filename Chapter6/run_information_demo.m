function results = run_information_demo()
%RUN_INFORMATION_DEMO Known versus unknown zeta with normal quadrature.
%
% This computes:
%   (i) state-dependent minimum feasible beta(zeta) with E[Xi^+] <= target;
%   (ii) one fixed beta satisfying the target only after averaging over zeta.
%
% The difference is reported as an adaptive-staffing gap. It is not labelled
% a classical value of perfect information because the two target
% formulations impose different constraints.

    params = struct();
    params.lambda_bar = 1;
    params.mu_bar = 1;
    params.epsilon = 0.20;
    params.gamma = 1;

    target = 0.25;

    sigma_F = params.epsilon/sqrt(3);
    zeta_sd = sigma_F*sqrt(params.lambda_bar/params.mu_bar);
    [zeta_nodes, weights] = normal_quadrature(0, zeta_sd, 81);

    options = struct();
    options.beta_lower = 0;
    options.beta_upper = 5;
    options.beta_floor = 0;
    options.beta_ceiling = 15;
    options.tolerance = 1e-10;

    known_tb = solve_beta_known_zeta( ...
        target, zeta_nodes, weights, 'TB', params, options);
    known_fsf = solve_beta_known_zeta( ...
        target, zeta_nodes, weights, 'FSF', params, options);

    [fixed_tb, fixed_tb_info] = solve_beta_unknown_zeta( ...
        target, zeta_nodes, weights, 'TB', params, options);
    [fixed_fsf, fixed_fsf_info] = solve_beta_unknown_zeta( ...
        target, zeta_nodes, weights, 'FSF', params, options);

    % The state-dependent optimum has a kink at beta=0. Use the
    % exact truncated-normal positive-part expectation, not GH quadrature,
    % for its expectation; retain node-wise solutions for plotting.
    exact_tb = expected_adaptive_beta_normal( ...
        target, 'TB', params, 0, zeta_sd, options);
    exact_fsf = expected_adaptive_beta_normal( ...
        target, 'FSF', params, 0, zeta_sd, options);
    known_tb.quadrature_expected_beta = known_tb.expected_beta;
    known_fsf.quadrature_expected_beta = known_fsf.expected_beta;
    known_tb.expected_beta = exact_tb.expected_beta;
    known_fsf.expected_beta = exact_fsf.expected_beta;
    known_tb.normal_formula = exact_tb;
    known_fsf.normal_formula = exact_fsf;

    results = struct();
    results.params = params;
    results.target = target;
    results.zeta_sd = zeta_sd;
    results.known_tb = known_tb;
    results.known_fsf = known_fsf;
    results.fixed_tb = fixed_tb;
    results.fixed_fsf = fixed_fsf;
    results.fixed_tb_info = fixed_tb_info;
    results.fixed_fsf_info = fixed_fsf_info;
    results.fairness_cost_known = known_tb.expected_beta-known_fsf.expected_beta;
    results.fairness_cost_unknown = fixed_tb-fixed_fsf;
    results.adaptive_gap_tb = fixed_tb-known_tb.expected_beta;
    results.adaptive_gap_fsf = fixed_fsf-known_fsf.expected_beta;

    fprintf('\nKnown versus unknown zeta\n');
    fprintf('  zeta standard deviation       : %.6f\n', zeta_sd);
    fprintf('  E[beta_TB(zeta)]              : %.6f\n', known_tb.expected_beta);
    fprintf('  E[beta_FSF(zeta)]             : %.6f\n', known_fsf.expected_beta);
    fprintf('  fixed beta_TB                 : %.6f\n', fixed_tb);
    fprintf('  fixed beta_FSF                : %.6f\n', fixed_fsf);
    fprintf('  fairness cost, known zeta     : %.6f\n', results.fairness_cost_known);
    fprintf('  fairness cost, unknown zeta   : %.6f\n', results.fairness_cost_unknown);
    fprintf('  adaptive-staffing gap, TB     : %.6f\n', results.adaptive_gap_tb);
    fprintf('  adaptive-staffing gap, FSF    : %.6f\n', results.adaptive_gap_fsf);

    package_dir = fileparts(mfilename('fullpath'));
    outdir = fullfile(package_dir, 'outputs');
    if ~exist(outdir, 'dir')
        mkdir(outdir);
    end

    fig = figure('Visible','off');
    plot(zeta_nodes, known_tb.beta_by_zeta, 'LineWidth', 1.5);
    hold on;
    plot(zeta_nodes, known_fsf.beta_by_zeta, '--', 'LineWidth', 1.5);
    xlabel('\zeta');
    ylabel('\beta_F^*(\zeta)');
    title('State-dependent staffing rule');
    legend('Totally blind','FSF','Location','best');
    grid on;
    saveas(fig, fullfile(outdir, 'beta_by_zeta.png'));
    close(fig);

    fid = fopen(fullfile(outdir, 'information_results.csv'), 'w');
    fprintf(fid, 'policy,expected_adaptive_beta,fixed_beta,adaptive_gap\n');
    fprintf(fid, 'TB,%.12g,%.12g,%.12g\n', ...
        known_tb.expected_beta, fixed_tb, results.adaptive_gap_tb);
    fprintf(fid, 'FSF,%.12g,%.12g,%.12g\n', ...
        known_fsf.expected_beta, fixed_fsf, results.adaptive_gap_fsf);
    fclose(fid);
end
