function out = solve_cost_perfect_information(zeta_nodes, weights, policy, params, costs, options)
%SOLVE_COST_PERFECT_INFORMATION State-contingent cost optimization.
%
% For each realized zeta_i, solve
%
%   min_{0 <= beta <= beta_max} J_r(beta,zeta_i),
%
% and average the optimized costs.

    if nargin < 6
        options = struct();
    end

    zeta_nodes = zeta_nodes(:);
    weights = weights(:);
    if numel(zeta_nodes) ~= numel(weights)
        error('zeta_nodes and weights must have the same length.');
    end
    if any(weights < 0) || ~(sum(weights) > 0)
        error('weights must be nonnegative and have positive sum.');
    end
    weights = weights/sum(weights);

    beta_max = get_option(options, 'beta_max', 10);
    opt_options.tolerance = get_option(options, 'tolerance', 1e-9);
    opt_options.max_iterations = get_option(options, 'max_iterations', 300);

    n = numel(zeta_nodes);
    beta = zeros(n,1);
    total_cost = zeros(n,1);
    staffing_cost = zeros(n,1);
    congestion_cost = zeros(n,1);
    expected_positive = zeros(n,1);
    optimizer_info = cell(n,1);

    for i = 1:n
        objective = @(x) diffusion_cost( ...
            x, zeta_nodes(i), policy, params, costs).total_cost;

        [beta(i), total_cost(i), optimizer_info{i}] = ...
            golden_section_min(objective, 0, beta_max, opt_options);

        details = diffusion_cost( ...
            beta(i), zeta_nodes(i), policy, params, costs);
        staffing_cost(i) = details.staffing_cost;
        congestion_cost(i) = details.congestion_cost;
        expected_positive(i) = details.moments.expected_positive;
    end

    out = struct();
    out.policy = policy;
    out.zeta_nodes = zeta_nodes;
    out.weights = weights;
    out.beta_by_zeta = beta;
    out.cost_by_zeta = total_cost;
    out.expected_positive_by_zeta = expected_positive;
    out.expected_beta = sum(weights.*beta);
    out.expected_total_cost = sum(weights.*total_cost);
    out.expected_staffing_cost = sum(weights.*staffing_cost);
    out.expected_congestion_cost = sum(weights.*congestion_cost);
    out.optimizer_info = optimizer_info;
end
