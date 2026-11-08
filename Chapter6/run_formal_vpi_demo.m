function results = run_formal_vpi_demo()
%RUN_FORMAL_VPI_DEMO Formal value-of-perfect-information calculation.
%
% Perfect information and no information use the same normalized expected
% cost objective. Therefore VPI_r = C_r^NI-C_r^PI is nonnegative.
%
% The baseline cost coefficients are illustrative.

    params = struct();
    params.lambda_bar = 1;
    params.mu_bar = 1;
    params.epsilon = 0.20;
    params.gamma = 1;

    costs = struct();
    costs.staffing = 0.50;
    costs.holding = 1;
    costs.abandonment = 1;

    sigma_F = params.epsilon/sqrt(3);
    zeta_sd = sigma_F*sqrt(params.lambda_bar/params.mu_bar);
    [zeta_nodes, weights] = normal_quadrature(0, zeta_sd, 81);

    options = struct();
    options.beta_max = 8;
    options.tolerance = 1e-10;
    options.max_iterations = 400;

    pi_tb = solve_cost_perfect_information_normal( ...
        0, zeta_sd, 'TB', params, costs, options);
    pi_fsf = solve_cost_perfect_information_normal( ...
        0, zeta_sd, 'FSF', params, costs, options);

    ni_tb = solve_cost_no_information( ...
        zeta_nodes, weights, 'TB', params, costs, options);
    ni_fsf = solve_cost_no_information( ...
        zeta_nodes, weights, 'FSF', params, costs, options);

    results = struct();
    results.params = params;
    results.costs = costs;
    results.zeta_sd = zeta_sd;
    results.PI_TB = pi_tb;
    results.PI_FSF = pi_fsf;
    results.NI_TB = ni_tb;
    results.NI_FSF = ni_fsf;
    results.VPI_TB = ni_tb.expected_total_cost-pi_tb.expected_total_cost;
    results.VPI_FSF = ni_fsf.expected_total_cost-pi_fsf.expected_total_cost;
    results.cost_of_blindness_PI = ...
        pi_tb.expected_total_cost-pi_fsf.expected_total_cost;
    results.cost_of_blindness_NI = ...
        ni_tb.expected_total_cost-ni_fsf.expected_total_cost;

    fprintf('\nFormal common-objective VPI analysis\n');
    fprintf('  PI expected beta, TB          : %.6f\n', pi_tb.expected_beta);
    fprintf('  PI expected beta, FSF         : %.6f\n', pi_fsf.expected_beta);
    fprintf('  NI fixed beta, TB             : %.6f\n', ni_tb.beta);
    fprintf('  NI fixed beta, FSF            : %.6f\n', ni_fsf.beta);
    fprintf('  PI cost, TB                   : %.6f\n', pi_tb.expected_total_cost);
    fprintf('  PI cost, FSF                  : %.6f\n', pi_fsf.expected_total_cost);
    fprintf('  NI cost, TB                   : %.6f\n', ni_tb.expected_total_cost);
    fprintf('  NI cost, FSF                  : %.6f\n', ni_fsf.expected_total_cost);
    fprintf('  VPI, TB                       : %.6f\n', results.VPI_TB);
    fprintf('  VPI, FSF                      : %.6f\n', results.VPI_FSF);
    fprintf('  cost of blind routing, PI     : %.6f\n', results.cost_of_blindness_PI);
    fprintf('  cost of blind routing, NI     : %.6f\n', results.cost_of_blindness_NI);

    package_dir = fileparts(mfilename('fullpath'));
    outdir = fullfile(package_dir, 'outputs');
    if ~exist(outdir, 'dir')
        mkdir(outdir);
    end

    fid = fopen(fullfile(outdir, 'formal_vpi_results.csv'), 'w');
    fprintf(fid, ['policy,expected_beta_PI,beta_NI,cost_PI,cost_NI,VPI,' ...
                  'expected_Eplus_PI,expected_Eplus_NI\n']);
    fprintf(fid, 'TB,%.12g,%.12g,%.12g,%.12g,%.12g,%.12g,%.12g\n', ...
        pi_tb.expected_beta, ni_tb.beta, ...
        pi_tb.expected_total_cost, ni_tb.expected_total_cost, ...
        results.VPI_TB, ...
        pi_tb.expected_positive, ...
        ni_tb.expected_positive);
    fprintf(fid, 'FSF,%.12g,%.12g,%.12g,%.12g,%.12g,%.12g,%.12g\n', ...
        pi_fsf.expected_beta, ni_fsf.beta, ...
        pi_fsf.expected_total_cost, ni_fsf.expected_total_cost, ...
        results.VPI_FSF, ...
        pi_fsf.expected_positive, ...
        ni_fsf.expected_positive);
    fclose(fid);

    fig = figure('Visible','off');
    plot(zeta_nodes, pi_tb.beta_by_zeta, 'LineWidth', 1.5);
    hold on;
    plot(zeta_nodes, pi_fsf.beta_by_zeta, '--', 'LineWidth', 1.5);
    xlabel('\zeta');
    ylabel('cost-optimal \beta_F^*(\zeta)');
    title('Perfect-information staffing rule');
    legend('Totally blind','FSF','Location','best');
    grid on;
    saveas(fig, fullfile(outdir, 'formal_vpi_beta_by_zeta.png'));
    close(fig);

    fig = figure('Visible','off');
    categories = categorical({'TB','FSF'});
    values = [results.VPI_TB, results.VPI_FSF];
    bar(categories, values);
    ylabel('C^{NI}-C^{PI}');
    title('Formal value of perfect information');
    grid on;
    saveas(fig, fullfile(outdir, 'formal_vpi_by_policy.png'));
    close(fig);
end
