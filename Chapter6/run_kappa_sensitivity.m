function results = run_kappa_sensitivity()
%RUN_KAPPA_SENSITIVITY Reproduce the new analytical [C]-[D] results.
%
% Fixed target q=0.25, lambda_bar=mu_bar=gamma=1, zeta=0.
% Reports exact TB-FSF target-slack gaps, coefficient differences, and
% the approximation (kappa_TB-kappa_FSF)*dbstar/dkappa at homogeneity.
% The leading-order epsilon approximation is epsilon*dbstar/dkappa.

    p = struct('lambda_bar',1,'mu_bar',1,'epsilon',0,'gamma',1);
    q = 0.25;
    op = struct('beta_floor',-20,'beta_lower',-4, ...
                'beta_upper',4,'beta_ceiling',20, ...
                'solve_mode','equality','tolerance',1e-12);

    b_hom = solve_beta_target(q,0,'TB',p,op);
    sh = kappa_sensitivity(b_hom,p.mu_bar,p.gamma,p.lambda_bar);
    hom_slope = -sh.dM_dkappa/sh.dM_db;

    epsilon = [0; 0.2; 0.4; 0.6; 0.75];
    n = numel(epsilon);
    bTB = zeros(n,1); bFSF = zeros(n,1);
    coefficient_difference = zeros(n,1);
    exact_slack_gap = zeros(n,1);
    coefficient_gap_approx = zeros(n,1);
    linear_epsilon_approx = zeros(n,1);
    for i=1:n
        p.epsilon = epsilon(i);
        bTB(i) = solve_beta_target(q,0,'TB',p,op);
        bFSF(i) = solve_beta_target(q,0,'FSF',p,op);
        kTB = policy_coefficient('TB',p.mu_bar,p.epsilon);
        kFSF = policy_coefficient('FSF',p.mu_bar,p.epsilon);
        coefficient_difference(i) = kTB-kFSF;
        exact_slack_gap(i) = bTB(i)-bFSF(i);
        coefficient_gap_approx(i) = coefficient_difference(i)*hom_slope;
        linear_epsilon_approx(i) = epsilon(i)*hom_slope;
    end

    result_table = table(epsilon,bTB,bFSF,coefficient_difference, ...
        exact_slack_gap,coefficient_gap_approx,linear_epsilon_approx, ...
        'VariableNames', {'epsilon','slack_TB','slack_FSF', ...
        'kappa_difference','exact_slack_gap', ...
        'coefficient_gap_approx','linear_epsilon_approx'});

    root = fileparts(mfilename('fullpath'));
    output_dir = fullfile(root,'outputs');
    if ~exist(output_dir,'dir'), mkdir(output_dir); end
    writetable(result_table,fullfile(output_dir,'kappa_sensitivity.csv'));

    f=figure('Visible','off');
    plot(epsilon,exact_slack_gap,'-o','LineWidth',1.5);
    hold on;
    plot(epsilon,coefficient_gap_approx,'--s','LineWidth',1.5);
    xlabel('heterogeneity half-width \epsilon');
    ylabel('required capacity-slack gap');
    title('Target-slack gap: exact versus first-order sensitivity');
    legend('Exact gap','Coefficient-gap sensitivity approximation', ...
           'Location','best');
    grid on;
    saveas(f,fullfile(output_dir,'kappa_sensitivity_gap.png'));
    close(f);

    results = struct();
    results.homogeneous_sensitivity = hom_slope;
    results.table = result_table;
    fprintf('\nAnalytic fairness-coefficient sensitivity\n');
    fprintf('  homogeneous db*/dkappa : %.9f\n',hom_slope);
    fprintf('  eps=0.20 exact/approx  : %.6f / %.6f\n', ...
        exact_slack_gap(2),coefficient_gap_approx(2));
    fprintf('  eps=0.75 exact/approx  : %.6f / %.6f\n', ...
        exact_slack_gap(end),coefficient_gap_approx(end));
end
