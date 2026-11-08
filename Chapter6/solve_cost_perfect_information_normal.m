function out = solve_cost_perfect_information_normal(zeta_mean, zeta_sd, policy, params, costs, options)
%SOLVE_COST_PERFECT_INFORMATION_NORMAL Accurate Gaussian-information cost.
%
% In the diffusion objective J(beta,zeta) = cs*beta+cq*M(a*beta+zeta),
% a=sqrt(lambda_bar*mu_bar), cq=holding+abandonment*gamma,
% the unrestricted optimal slack b_c solves cs/a+cq*M'(b_c)=0.
% Provided cs/a < cq/gamma, the operational rule is
%   beta*(zeta) = max(0,(b_c-zeta)/a).
% If cs/a >= cq/gamma, beta*(zeta)=0 everywhere.
%
% For Gaussian zeta, integrate the smooth congestion contribution only
% on zeta>=b_c. Expected beta and the probability below the threshold
% are available in closed form. This avoids Gauss-Hermite error caused
% by the kink at beta=0. The original quadrature solver remains available
% for arbitrary discrete environments.
%
% Uses MATLAB's base 'integral' and no optional toolbox.

    if nargin < 6, options = struct(); end
    if ~(isscalar(zeta_sd) && isfinite(zeta_sd) && zeta_sd >= 0)
        error('zeta_sd must be nonnegative.');
    end
    a = sqrt(params.lambda_bar*params.mu_bar);
    cs = costs.staffing;
    cq = costs.holding+costs.abandonment*params.gamma;
    if ~(isfinite(cs) && cs > 0 && isfinite(cq) && cq > 0)
        error('Staffing and total congestion coefficients must be positive.');
    end
    kappa = policy_coefficient(policy, params.mu_bar, params.epsilon);
    lb = params.lambda_bar;
    gamma = params.gamma;
    ratio = cs/(cq*a);

    [plot_nodes, plot_weights] = normal_quadrature(zeta_mean, zeta_sd, 81);
    % At zero variance, the original optimizer is exact and simpler.
    if zeta_sd == 0
        node_sol = solve_cost_perfect_information( ...
            zeta_mean, 1, policy, params, costs, options);
        out = node_sol;
        out.method = 'deterministic';
        out.expected_positive = out.expected_positive_by_zeta(1);
        out.slack_threshold = NaN;
        return;
    end

    % The left-tail slope of M is -1/gamma; if staffing costs more
    % than the maximal marginal congestion saving, zero is optimal.
    if ratio >= 1/gamma
        bc = -Inf;
    else
        left = -8*max(1,sqrt(lb/gamma));
        right = 8*max(1,sqrt(lb/gamma));
        for j = 1:30
            if slack_derivative(left) < 0, break; end
            left = 2*left;
        end
        for j = 1:30
            if slack_derivative(right) > 0, break; end
            right = 2*right;
        end
        if ~(slack_derivative(left) < 0 && slack_derivative(right) > 0)
            error('Unable to bracket the unconstrained cost-optimal slack.');
        end
        for j = 1:110
            mid = (left+right)/2;
            if slack_derivative(mid) < 0
                left = mid;
            else
                right = mid;
            end
            if (right-left) < 1e-11*max(1,abs(mid)), break; end
        end
        bc = (left+right)/2;
    end

    if isinf(bc)
        p_lower = 0;
        expected_beta = 0;
        m_lower = 0;
        low_t = -12;
    else
        d = (bc-zeta_mean)/zeta_sd;
        p_lower = 0.5*erfc(-d/sqrt(2));
        pdf_at_d = exp(-0.5*d^2)/sqrt(2*pi);
        expected_beta = max(0, ((bc-zeta_mean)*p_lower+zeta_sd*pdf_at_d)/a);
        m_lower = p_lower*stationary_moments( ...
            bc,kappa,gamma,lb).expected_positive;
        low_t = max(-12,d);
    end

    % Integrate high-slack region using standardized N(0,1) variable.
    % Gaussian mass outside [-12,12] is < 4e-33.
    m_upper = 0;
    if low_t < 12
        m_upper = integral(@(t) arrayfun(@high_part,t), ...
            low_t,12,'RelTol',1e-10,'AbsTol',1e-12);
    end
    eplus = m_lower+m_upper;
    expected_staffing = cs*expected_beta;
    expected_congestion = cq*eplus;

    n = numel(plot_nodes);
    plot_beta = zeros(n,1);
    plot_cost = zeros(n,1);
    plot_eplus = zeros(n,1);
    for i = 1:n
        if isinf(bc)
            plot_beta(i) = 0;
        else
            plot_beta(i) = max(0,(bc-plot_nodes(i))/a);
        end
        vals = diffusion_cost( ...
            plot_beta(i),plot_nodes(i),policy,params,costs);
        plot_cost(i) = vals.total_cost;
        plot_eplus(i) = vals.moments.expected_positive;
    end

    out = struct();
    out.policy = policy;
    out.method = 'split-normal';
    out.slack_threshold = bc;
    out.zeta_mean = zeta_mean;
    out.zeta_sd = zeta_sd;
    out.zeta_nodes = plot_nodes;
    out.weights = plot_weights;
    out.beta_by_zeta = plot_beta;
    out.cost_by_zeta = plot_cost;
    out.expected_positive_by_zeta = plot_eplus;
    out.expected_beta = expected_beta;
    out.expected_positive = eplus;
    out.expected_total_cost = expected_staffing+expected_congestion;
    out.expected_staffing_cost = expected_staffing;
    out.expected_congestion_cost = expected_congestion;
    out.prob_positive_staffing = p_lower;

    function v = slack_derivative(b)
        sens = kappa_sensitivity(b,kappa,gamma,lb);
        v = cs/a+cq*sens.dM_db;
    end

    function y = high_part(t)
        z = zeta_mean+zeta_sd*t;
        m = stationary_moments(z,kappa,gamma,lb);
        y = m.expected_positive*exp(-0.5*t*t)/sqrt(2*pi);
    end
end
