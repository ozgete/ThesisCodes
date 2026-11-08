function out = solve_cost_no_information(zeta_nodes, weights, policy, params, costs, options)
%SOLVE_COST_NO_INFORMATION Fixed staffing before zeta is observed.
%
% Solve
%
%   min_{0 <= beta <= beta_max} E_zeta[J_r(beta,zeta)].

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

    objective = @(beta) expected_cost(beta);

    [beta_star, total_cost, optimizer_info] = ...
        golden_section_min(objective, 0, beta_max, opt_options);

    node_staffing_cost = zeros(size(zeta_nodes));
    node_congestion_cost = zeros(size(zeta_nodes));
    node_expected_positive = zeros(size(zeta_nodes));

    for i = 1:numel(zeta_nodes)
        details = diffusion_cost( ...
            beta_star, zeta_nodes(i), policy, params, costs);
        node_staffing_cost(i) = details.staffing_cost;
        node_congestion_cost(i) = details.congestion_cost;
        node_expected_positive(i) = details.moments.expected_positive;
    end

    out = struct();
    out.policy = policy;
    out.beta = beta_star;
    out.expected_total_cost = total_cost;
    out.expected_staffing_cost = sum(weights.*node_staffing_cost);
    out.expected_congestion_cost = sum(weights.*node_congestion_cost);
    out.expected_positive = sum(weights.*node_expected_positive);
    out.zeta_nodes = zeta_nodes;
    out.weights = weights;
    out.optimizer_info = optimizer_info;

    function value = expected_cost(beta)
        values = zeros(size(zeta_nodes));
        for ii = 1:numel(zeta_nodes)
            values(ii) = diffusion_cost( ...
                beta, zeta_nodes(ii), policy, params, costs).total_cost;
        end
        value = sum(weights.*values);
    end
end
