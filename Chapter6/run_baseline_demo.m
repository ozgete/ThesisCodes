function results = run_baseline_demo()
%RUN_BASELINE_DEMO Fixed-zeta comparison of TB and FSF.
%
% Results and a plot are saved under the package's outputs directory.

    params = struct();
    params.lambda_bar = 1;
    params.mu_bar = 1;
    params.epsilon = 0.20;
    params.gamma = 1;

    target = 0.25;
    zeta = 0;

    options = struct();
    options.beta_lower = 0;
    options.beta_upper = 4;
    options.beta_floor = 0;
    options.beta_ceiling = 10;
    options.tolerance = 1e-11;

    [beta_tb, info_tb] = solve_beta_target(target, zeta, 'TB', params, options);
    [beta_fsf, info_fsf] = solve_beta_target(target, zeta, 'FSF', params, options);

    results = struct();
    results.params = params;
    results.target = target;
    results.zeta = zeta;
    results.beta_tb = beta_tb;
    results.beta_fsf = beta_fsf;
    results.extra_beta_tb = beta_tb-beta_fsf;
    results.info_tb = info_tb;
    results.info_fsf = info_fsf;

    fprintf('\nBaseline fixed-zeta comparison\n');
    fprintf('  target E[Xi^+]     : %.6f\n', target);
    fprintf('  kappa_TB           : %.6f\n', info_tb.kappa);
    fprintf('  kappa_FSF          : %.6f\n', info_fsf.kappa);
    fprintf('  beta_TB            : %.6f\n', beta_tb);
    fprintf('  beta_FSF           : %.6f\n', beta_fsf);
    fprintf('  beta_TB-beta_FSF   : %.6f\n', beta_tb-beta_fsf);

    beta_grid = linspace(-1, 3, 301);
    e_tb = zeros(size(beta_grid));
    e_fsf = zeros(size(beta_grid));
    for i = 1:numel(beta_grid)
        a = staffing_drift(beta_grid(i), zeta, ...
                           params.lambda_bar, params.mu_bar);
        e_tb(i) = stationary_moments( ...
            a, info_tb.kappa, params.gamma, params.lambda_bar).expected_positive;
        e_fsf(i) = stationary_moments( ...
            a, info_fsf.kappa, params.gamma, params.lambda_bar).expected_positive;
    end

    package_dir = fileparts(mfilename('fullpath'));
    outdir = fullfile(package_dir, 'outputs');
    if ~exist(outdir, 'dir')
        mkdir(outdir);
    end

    fig = figure('Visible','off');
    plot(beta_grid, e_tb, 'LineWidth', 1.5);
    hold on;
    plot(beta_grid, e_fsf, '--', 'LineWidth', 1.5);
    plot(beta_grid, target*ones(size(beta_grid)), ':', 'LineWidth', 1.2);
    xlabel('\beta_F');
    ylabel('E[\xi^+(\infty)]');
    title('Stationary congestion versus safety staffing');
    legend('Totally blind','FSF','Target','Location','best');
    grid on;
    saveas(fig, fullfile(outdir, 'baseline_eplus_vs_beta.png'));
    close(fig);

    fid = fopen(fullfile(outdir, 'baseline_results.csv'), 'w');
    fprintf(fid, 'policy,kappa,beta,target,expected_positive,prob_positive,expected_negative,abandonment_rate\n');
    fprintf(fid, 'TB,%.12g,%.12g,%.12g,%.12g,%.12g,%.12g,%.12g\n', ...
        info_tb.kappa, beta_tb, target, ...
        info_tb.moments.expected_positive, info_tb.moments.prob_positive, ...
        info_tb.moments.expected_negative, info_tb.moments.abandonment_rate);
    fprintf(fid, 'FSF,%.12g,%.12g,%.12g,%.12g,%.12g,%.12g,%.12g\n', ...
        info_fsf.kappa, beta_fsf, target, ...
        info_fsf.moments.expected_positive, info_fsf.moments.prob_positive, ...
        info_fsf.moments.expected_negative, info_fsf.moments.abandonment_rate);
    fclose(fid);
end
