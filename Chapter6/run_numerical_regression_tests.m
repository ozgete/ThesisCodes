function report = run_numerical_regression_tests()
%RUN_NUMERICAL_REGRESSION_TESTS Check core numerics and high-sigma VPI.
%
% Run this after unpacking the ZIP in MATLAB (no add-on toolbox needed).
% The VPI reference values were obtained using independent numerical
% integration in Python/SciPy, NOT by executing the MATLAB scripts.

    p = struct('lambda_bar',1,'mu_bar',1,'epsilon',0.2,'gamma',1);
    opts = struct('beta_floor',0,'beta_lower',0,'beta_upper',4, ...
                  'beta_ceiling',20,'tolerance',1e-11);
    tb = solve_beta_target(0.25,0,'TB',p,opts);
    fsf = solve_beta_target(0.25,0,'FSF',p,opts);
    assert(abs(tb-0.3486847118)<2e-7,'TB baseline staffing mismatch.');
    assert(abs(fsf-0.2828913314)<2e-7,'FSF baseline staffing mismatch.');

    s=kappa_sensitivity(tb,policy_coefficient('TB',1,0.2),1,1);
    h=1e-5;
    kp=policy_coefficient('TB',1,0.2);
    fd_k = (stationary_moments(tb,kp+h,1,1).expected_positive ...
           -stationary_moments(tb,kp-h,1,1).expected_positive)/(2*h);
    fd_b = (stationary_moments(tb+h,kp,1,1).expected_positive ...
           -stationary_moments(tb-h,kp,1,1).expected_positive)/(2*h);
    assert(abs(fd_k-s.dM_dkappa)<1e-7,'kappa derivative mismatch.');
    assert(abs(fd_b-s.dM_db)<1e-7,'slack derivative mismatch.');

    c = struct('staffing',0.25,'holding',1,'abandonment',0);
    op = struct('beta_max',12,'tolerance',1e-10,'max_iterations',400);
    [nodes,w] = normal_quadrature(0,0.75,81);
    pi_tb=solve_cost_perfect_information_normal(0,0.75,'TB',p,c,op);
    pi_fsf=solve_cost_perfect_information_normal(0,0.75,'FSF',p,c,op);
    ni_tb=solve_cost_no_information(nodes,w,'TB',p,c,op);
    ni_fsf=solve_cost_no_information(nodes,w,'FSF',p,c,op);
    vpi_tb=ni_tb.expected_total_cost-pi_tb.expected_total_cost;
    vpi_fsf=ni_fsf.expected_total_cost-pi_fsf.expected_total_cost;
    assert(abs(vpi_tb-0.07268133199)<2e-6,'High-sigma TB VPI mismatch.');
    assert(abs(vpi_fsf-0.07717627243)<2e-6,'High-sigma FSF VPI mismatch.');

    report=struct();
    report.baseline_beta_TB=tb;
    report.baseline_beta_FSF=fsf;
    report.VPI_high_sigma_TB=vpi_tb;
    report.VPI_high_sigma_FSF=vpi_fsf;
    fprintf('\nRegression tests passed. High-sigma VPI TB=%.8f, FSF=%.8f\n', ...
        vpi_tb,vpi_fsf);
end
