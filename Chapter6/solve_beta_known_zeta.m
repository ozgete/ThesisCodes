function out = solve_beta_known_zeta(target, zeta_nodes, weights, policy, params, options)
%SOLVE_BETA_KNOWN_ZETA State-dependent staffing when zeta is observed.
%
% For each zeta_i, solves
%   min {beta_i >= beta_floor : E[Xi^+ | zeta_i,beta_i] <= target},
% then reports sum_i weights_i beta_i.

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

    beta = zeros(size(zeta_nodes));
    infos = cell(size(zeta_nodes));
    for i = 1:numel(zeta_nodes)
        [beta(i), infos{i}] = solve_beta_target( ...
            target, zeta_nodes(i), policy, params, options);
    end

    out = struct();
    out.policy = policy;
    out.target = target;
    out.zeta_nodes = zeta_nodes;
    out.weights = weights;
    out.beta_by_zeta = beta;
    out.expected_beta = sum(weights.*beta);
    out.infos = infos;
end
