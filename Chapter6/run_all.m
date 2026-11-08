function output = run_all()
%RUN_ALL Validate formulas and run all current experiments.

    output = struct();
    output.validation = validate_stationary_moments();
    output.regression_tests = run_numerical_regression_tests();
    output.baseline = run_baseline_demo();
    output.information = run_information_demo();
    output.sensitivity = run_sensitivity_analysis();
    output.kappa_sensitivity = run_kappa_sensitivity();
    output.formal_vpi = run_formal_vpi_demo();
    output.final_analysis = run_final_analysis();

    fprintf('\nAll current cost-of-fairness computations completed.\n');
end
