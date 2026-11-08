function out = diffusion_cost(beta, zeta, policy, params, costs)
%DIFFUSION_COST Normalized diffusion-scale operating cost.
%
%   J_r(beta,zeta)
%     = c_s*beta
%       + (h + c_a*gamma) E[Xi_r^+(infinity) | beta,zeta].
%
% The common fluid staffing term has been removed. The operational problem
% imposes beta >= 0.

    if ~(isscalar(beta) && isfinite(beta) && beta >= 0)
        error('beta must be a nonnegative finite scalar.');
    end
    if ~(isscalar(zeta) && isfinite(zeta))
        error('zeta must be a finite scalar.');
    end

    required = {'staffing','holding','abandonment'};
    for i = 1:numel(required)
        if ~isfield(costs, required{i})
            error('Missing costs.%s.', required{i});
        end
        value = costs.(required{i});
        if ~(isscalar(value) && isfinite(value) && value >= 0)
            error('costs.%s must be nonnegative and finite.', required{i});
        end
    end

    kappa = policy_coefficient(policy, params.mu_bar, params.epsilon);
    a = staffing_drift(beta, zeta, params.lambda_bar, params.mu_bar);
    moments = stationary_moments(a, kappa, params.gamma, params.lambda_bar);

    congestion_weight = costs.holding + costs.abandonment*params.gamma;
    staffing_cost = costs.staffing*beta;
    congestion_cost = congestion_weight*moments.expected_positive;

    out = struct();
    out.policy = policy;
    out.beta = beta;
    out.zeta = zeta;
    out.kappa = kappa;
    out.a = a;
    out.moments = moments;
    out.congestion_weight = congestion_weight;
    out.staffing_cost = staffing_cost;
    out.congestion_cost = congestion_cost;
    out.total_cost = staffing_cost + congestion_cost;
end
