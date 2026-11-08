function results = run_final_analysis()
%RUN_FINAL_ANALYSIS Complete the final numerical layer.
%
% Adds:
%   1. sensitivity to rho = c_s/(h+c_a*gamma);
%   2. formal VPI versus uncertainty;
%   3. formal VPI versus service-rate heterogeneity;
%   4. optimized TB-minus-FSF cost gaps;
%   5. finite-offered-load staffing translations.
%
% All cost calculations impose beta_F >= 0. Multiplying every cost
% coefficient by the same positive constant does not change the optimizer,
% so the cost-ratio study normalizes the congestion coefficient to one.

    params = struct();
    params.lambda_bar = 1;
    params.mu_bar = 1;
    params.epsilon = 0.20;
    params.gamma = 1;

    options = struct();
    options.beta_max = 12;
    options.tolerance = 1e-10;
    options.max_iterations = 400;

    package_dir = fileparts(mfilename('fullpath'));
    outdir = fullfile(package_dir, 'outputs');
    if ~exist(outdir, 'dir')
        mkdir(outdir);
    end

    %% Relative staffing-price sensitivity
    rho_grid = logspace(-2, log10(2), 31)';
    n = numel(rho_grid);

    expected_beta_pi_tb = zeros(n,1);
    expected_beta_pi_fsf = zeros(n,1);
    beta_ni_tb = zeros(n,1);
    beta_ni_fsf = zeros(n,1);
    vpi_tb = zeros(n,1);
    vpi_fsf = zeros(n,1);
    routing_gap_pi = zeros(n,1);
    routing_gap_ni = zeros(n,1);

    sigma_F = params.epsilon/sqrt(3);
    zeta_sd = sigma_F*sqrt(params.lambda_bar/params.mu_bar);
    [zeta_nodes, weights] = normal_quadrature(0, zeta_sd, 81);

    for i = 1:n
        costs = normalized_costs(rho_grid(i));

        pi_tb = solve_cost_perfect_information_normal( ...
            0, zeta_sd, 'TB', params, costs, options);
        pi_fsf = solve_cost_perfect_information_normal( ...
            0, zeta_sd, 'FSF', params, costs, options);
        ni_tb = solve_cost_no_information( ...
            zeta_nodes, weights, 'TB', params, costs, options);
        ni_fsf = solve_cost_no_information( ...
            zeta_nodes, weights, 'FSF', params, costs, options);

        expected_beta_pi_tb(i) = pi_tb.expected_beta;
        expected_beta_pi_fsf(i) = pi_fsf.expected_beta;
        beta_ni_tb(i) = ni_tb.beta;
        beta_ni_fsf(i) = ni_fsf.beta;
        vpi_tb(i) = ni_tb.expected_total_cost-pi_tb.expected_total_cost;
        vpi_fsf(i) = ni_fsf.expected_total_cost-pi_fsf.expected_total_cost;
        routing_gap_pi(i) = ...
            pi_tb.expected_total_cost-pi_fsf.expected_total_cost;
        routing_gap_ni(i) = ...
            ni_tb.expected_total_cost-ni_fsf.expected_total_cost;
    end

    cost_ratio_table = table( ...
        rho_grid, expected_beta_pi_tb, expected_beta_pi_fsf, ...
        beta_ni_tb, beta_ni_fsf, vpi_tb, vpi_fsf, ...
        routing_gap_pi, routing_gap_ni, ...
        'VariableNames', { ...
        'rho','expected_beta_PI_TB','expected_beta_PI_FSF', ...
        'beta_NI_TB','beta_NI_FSF','VPI_TB','VPI_FSF', ...
        'routing_cost_gap_PI','routing_cost_gap_NI'});
    writetable(cost_ratio_table, ...
        fullfile(outdir, 'final_cost_ratio_sensitivity.csv'));

    fig = figure('Visible','off');
    semilogx(rho_grid, expected_beta_pi_tb, 'LineWidth', 1.5);
    hold on;
    semilogx(rho_grid, expected_beta_pi_fsf, '--', 'LineWidth', 1.5);
    semilogx(rho_grid, beta_ni_tb, ':', 'LineWidth', 1.5);
    semilogx(rho_grid, beta_ni_fsf, '-.', 'LineWidth', 1.5);
    xlabel('\rho=c_s/(h+c_a\gamma)');
    ylabel('optimal safety staffing');
    title('Cost-optimal staffing versus relative staffing price');
    legend('TB, perfect information','FSF, perfect information', ...
           'TB, no information','FSF, no information', ...
           'Location','best');
    grid on;
    saveas(fig, fullfile(outdir, 'final_cost_ratio_staffing.png'));
    close(fig);

    fig = figure('Visible','off');
    semilogx(rho_grid, vpi_tb, 'LineWidth', 1.5);
    hold on;
    semilogx(rho_grid, vpi_fsf, '--', 'LineWidth', 1.5);
    xlabel('\rho=c_s/(h+c_a\gamma)');
    ylabel('C^{NI}-C^{PI}');
    title('Formal value of information versus relative staffing price');
    legend('Totally blind','FSF','Location','best');
    grid on;
    saveas(fig, fullfile(outdir, 'final_cost_ratio_vpi.png'));
    close(fig);

    fig = figure('Visible','off');
    semilogx(rho_grid, routing_gap_pi, 'LineWidth', 1.5);
    hold on;
    semilogx(rho_grid, routing_gap_ni, '--', 'LineWidth', 1.5);
    xlabel('\rho=c_s/(h+c_a\gamma)');
    ylabel('optimized TB cost - optimized FSF cost');
    title('Cost of blind routing versus relative staffing price');
    legend('Perfect information','No information','Location','best');
    grid on;
    saveas(fig, fullfile(outdir, 'final_cost_ratio_routing_gap.png'));
    close(fig);

    %% VPI versus uncertainty
    zeta_sd_grid = linspace(0,0.75,16)';
    n = numel(zeta_sd_grid);
    vpi_sigma_tb = zeros(n,1);
    vpi_sigma_fsf = zeros(n,1);
    routing_sigma_pi = zeros(n,1);
    routing_sigma_ni = zeros(n,1);

    costs = normalized_costs(0.25);

    for i = 1:n
        [nodes, w] = normal_quadrature(0, zeta_sd_grid(i), 81);

        pi_tb = solve_cost_perfect_information_normal( ...
            0, zeta_sd_grid(i), 'TB', params, costs, options);
        pi_fsf = solve_cost_perfect_information_normal( ...
            0, zeta_sd_grid(i), 'FSF', params, costs, options);
        ni_tb = solve_cost_no_information( ...
            nodes, w, 'TB', params, costs, options);
        ni_fsf = solve_cost_no_information( ...
            nodes, w, 'FSF', params, costs, options);

        vpi_sigma_tb(i) = ...
            ni_tb.expected_total_cost-pi_tb.expected_total_cost;
        vpi_sigma_fsf(i) = ...
            ni_fsf.expected_total_cost-pi_fsf.expected_total_cost;
        routing_sigma_pi(i) = ...
            pi_tb.expected_total_cost-pi_fsf.expected_total_cost;
        routing_sigma_ni(i) = ...
            ni_tb.expected_total_cost-ni_fsf.expected_total_cost;
    end

    vpi_uncertainty_table = table( ...
        zeta_sd_grid, vpi_sigma_tb, vpi_sigma_fsf, ...
        routing_sigma_pi, routing_sigma_ni, ...
        'VariableNames', { ...
        'zeta_sd','VPI_TB','VPI_FSF', ...
        'routing_cost_gap_PI','routing_cost_gap_NI'});
    writetable(vpi_uncertainty_table, ...
        fullfile(outdir, 'final_vpi_uncertainty_sensitivity.csv'));

    fig = figure('Visible','off');
    plot(zeta_sd_grid, vpi_sigma_tb, 'LineWidth', 1.5);
    hold on;
    plot(zeta_sd_grid, vpi_sigma_fsf, '--', 'LineWidth', 1.5);
    xlabel('uncertainty standard deviation \sigma_\zeta');
    ylabel('C^{NI}-C^{PI}');
    title('Formal value of information versus uncertainty');
    legend('Totally blind','FSF','Location','best');
    grid on;
    saveas(fig, fullfile(outdir, 'final_vpi_vs_uncertainty.png'));
    close(fig);

    %% VPI versus heterogeneity, holding the shock distribution fixed
    epsilon_grid = linspace(0,0.75,16)';
    n = numel(epsilon_grid);
    vpi_epsilon_tb = zeros(n,1);
    vpi_epsilon_fsf = zeros(n,1);
    routing_epsilon_pi = zeros(n,1);
    routing_epsilon_ni = zeros(n,1);

    fixed_zeta_sd = 0.20/sqrt(3);
    [nodes, w] = normal_quadrature(0, fixed_zeta_sd, 81);

    for i = 1:n
        p = params;
        p.epsilon = epsilon_grid(i);

        pi_tb = solve_cost_perfect_information_normal( ...
            0, fixed_zeta_sd, 'TB', p, costs, options);
        pi_fsf = solve_cost_perfect_information_normal( ...
            0, fixed_zeta_sd, 'FSF', p, costs, options);
        ni_tb = solve_cost_no_information( ...
            nodes, w, 'TB', p, costs, options);
        ni_fsf = solve_cost_no_information( ...
            nodes, w, 'FSF', p, costs, options);

        vpi_epsilon_tb(i) = ...
            ni_tb.expected_total_cost-pi_tb.expected_total_cost;
        vpi_epsilon_fsf(i) = ...
            ni_fsf.expected_total_cost-pi_fsf.expected_total_cost;
        routing_epsilon_pi(i) = ...
            pi_tb.expected_total_cost-pi_fsf.expected_total_cost;
        routing_epsilon_ni(i) = ...
            ni_tb.expected_total_cost-ni_fsf.expected_total_cost;
    end

    vpi_heterogeneity_table = table( ...
        epsilon_grid, vpi_epsilon_tb, vpi_epsilon_fsf, ...
        routing_epsilon_pi, routing_epsilon_ni, ...
        'VariableNames', { ...
        'epsilon','VPI_TB','VPI_FSF', ...
        'routing_cost_gap_PI','routing_cost_gap_NI'});
    writetable(vpi_heterogeneity_table, ...
        fullfile(outdir, 'final_vpi_heterogeneity_sensitivity.csv'));

    fig = figure('Visible','off');
    plot(epsilon_grid, vpi_epsilon_tb, 'LineWidth', 1.5);
    hold on;
    plot(epsilon_grid, vpi_epsilon_fsf, '--', 'LineWidth', 1.5);
    xlabel('heterogeneity half-width \epsilon');
    ylabel('C^{NI}-C^{PI}');
    title('Formal value of information versus heterogeneity');
    legend('Totally blind','FSF','Location','best');
    grid on;
    saveas(fig, fullfile(outdir, 'final_vpi_vs_heterogeneity.png'));
    close(fig);

    fig = figure('Visible','off');
    plot(epsilon_grid, routing_epsilon_pi, 'LineWidth', 1.5);
    hold on;
    plot(epsilon_grid, routing_epsilon_ni, '--', 'LineWidth', 1.5);
    xlabel('heterogeneity half-width \epsilon');
    ylabel('optimized TB cost - optimized FSF cost');
    title('Optimized cost of blind routing versus heterogeneity');
    legend('Perfect information','No information','Location','best');
    grid on;
    saveas(fig, ...
        fullfile(outdir, 'final_routing_cost_gap_vs_heterogeneity.png'));
    close(fig);

    %% Finite-load translation
    target = 0.25;
    target_options = struct();
    target_options.beta_lower = 0;
    target_options.beta_upper = 4;
    target_options.beta_floor = 0;
    target_options.beta_ceiling = 20;
    target_options.solve_mode = 'minimum_feasible';
    target_options.tolerance = 1e-11;

    beta_target_tb = solve_beta_target( ...
        target, 0, 'TB', params, target_options);
    beta_target_fsf = solve_beta_target( ...
        target, 0, 'FSF', params, target_options);

    [nodes, w] = normal_quadrature(0, zeta_sd, 81);
    cost_ni_tb = solve_cost_no_information( ...
        nodes, w, 'TB', params, normalized_costs(0.25), options);
    cost_ni_fsf = solve_cost_no_information( ...
        nodes, w, 'FSF', params, normalized_costs(0.25), options);

    offered_load = [100; 500; 1000; 5000; 10000];
    target_servers_tb = ceil( ...
        offered_load+beta_target_tb*sqrt(offered_load));
    target_servers_fsf = ceil( ...
        offered_load+beta_target_fsf*sqrt(offered_load));
    target_extra_servers = target_servers_tb-target_servers_fsf;

    cost_servers_tb = ceil( ...
        offered_load+cost_ni_tb.beta*sqrt(offered_load));
    cost_servers_fsf = ceil( ...
        offered_load+cost_ni_fsf.beta*sqrt(offered_load));
    cost_extra_servers = cost_servers_tb-cost_servers_fsf;

    finite_n_table = table( ...
        offered_load, target_servers_tb, target_servers_fsf, ...
        target_extra_servers, cost_servers_tb, cost_servers_fsf, ...
        cost_extra_servers, ...
        'VariableNames', { ...
        'offered_load','target_servers_TB','target_servers_FSF', ...
        'target_extra_servers','cost_opt_servers_TB', ...
        'cost_opt_servers_FSF','cost_opt_extra_servers'});
    writetable(finite_n_table, ...
        fullfile(outdir, 'final_finite_load_translation.csv'));

    fig = figure('Visible','off');
    semilogx(offered_load, target_extra_servers, '-o', 'LineWidth', 1.5);
    hold on;
    semilogx(offered_load, cost_extra_servers, '--s', 'LineWidth', 1.5);
    xlabel('offered load R^n');
    ylabel('additional TB servers relative to FSF');
    title('Finite-load translation of the diffusion staffing gap');
    legend('Common congestion target','Cost-optimal staffing', ...
           'Location','best');
    grid on;
    saveas(fig, fullfile(outdir, 'final_finite_load_extra_servers.png'));
    close(fig);

    results = struct();
    results.cost_ratio = cost_ratio_table;
    results.vpi_uncertainty = vpi_uncertainty_table;
    results.vpi_heterogeneity = vpi_heterogeneity_table;
    results.finite_load = finite_n_table;

    fprintf('\nFinal analysis completed.\n');
    fprintf('Additional CSV files and figures were written to %s.\n', outdir);
end

function costs = normalized_costs(rho)
    costs = struct();
    costs.staffing = rho;
    costs.holding = 1;
    costs.abandonment = 0;
end
