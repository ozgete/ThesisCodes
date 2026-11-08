function [beta_star, info] = solve_beta_unknown_zeta(target, zeta_nodes, weights, policy, params, options)
%SOLVE_BETA_UNKNOWN_ZETA Fixed staffing before zeta is observed.
%
% In minimum_feasible mode this solves
%
%   inf { beta : sum_i w_i E[Xi^+(beta,zeta_i)] <= target }.
%
% Equality mode requires the averaged target to hold with equality.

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

    kappa = policy_coefficient(policy, params.mu_bar, params.epsilon);
    c = sqrt(params.lambda_bar*params.mu_bar);

    beta_floor = get_option(options, 'beta_floor', -50);
    beta_ceiling = get_option(options, 'beta_ceiling', 50);
    lo = max(get_option(options, 'beta_lower', -4), beta_floor);
    hi = min(get_option(options, 'beta_upper', 4), beta_ceiling);
    tol = get_option(options, 'tolerance', 1e-10);
    maxit = get_option(options, 'max_iterations', 200);
    expand = get_option(options, 'expand_bracket', true);
    solve_mode = get_option(options, 'solve_mode', 'minimum_feasible');

    if isstring(solve_mode)
        solve_mode = char(solve_mode);
    end
    is_minimum_feasible = strcmpi(strtrim(solve_mode), 'minimum_feasible');
    is_equality = strcmpi(strtrim(solve_mode), 'equality');
    if ~(is_minimum_feasible || is_equality)
        error('options.solve_mode must be ''minimum_feasible'' or ''equality''.');
    end

    [g_lo, ~] = objective(lo);
    [g_hi, ~] = objective(hi);

    if expand
        for j = 1:80
            root_bracketed = (g_lo >= 0 && g_hi <= 0);
            floor_feasible = (lo <= beta_floor+tol && g_lo <= 0);
            if root_bracketed || floor_feasible
                break;
            end

            width = max(hi-lo, 1);
            changed = false;

            if g_lo < 0 && lo > beta_floor
                lo = max(beta_floor, lo-width);
                [g_lo, ~] = objective(lo);
                changed = true;
            end

            if g_hi > 0 && hi < beta_ceiling
                hi = min(beta_ceiling, hi+width);
                [g_hi, ~] = objective(hi);
                changed = true;
            end

            if ~changed
                break;
            end
        end
    end

    boundary_solution = false;

    if is_minimum_feasible && lo <= beta_floor+tol && g_lo <= tol
        beta_star = beta_floor;
        [residual, mean_eplus, node_moments] = objective(beta_star);
        iterations = 0;
        boundary_solution = true;
    else
        if ~(g_lo >= 0 && g_hi <= 0)
            if g_hi > 0
                error(['The average target is infeasible up to ' ...
                       'beta_ceiling=%.6g. Residual=%.6g.'], ...
                       beta_ceiling, g_hi);
            end
            error(['An equality root is not bracketed on [%.6g, %.6g]. ' ...
                   'Endpoint residuals are %.6g and %.6g.'], ...
                   lo, hi, g_lo, g_hi);
        end

        iterations = 0;
        for iterations = 1:maxit
            mid = 0.5*(lo+hi);
            [g_mid, ~] = objective(mid);

            if abs(g_mid) <= tol || 0.5*(hi-lo) <= tol
                lo = mid;
                hi = mid;
                break;
            end

            if g_mid > 0
                lo = mid;
            else
                hi = mid;
            end
        end

        beta_star = 0.5*(lo+hi);
        [residual, mean_eplus, node_moments] = objective(beta_star);
    end

    info = struct();
    info.policy = policy;
    info.kappa = kappa;
    info.target = target;
    info.beta = beta_star;
    info.expected_positive = mean_eplus;
    info.final_error = residual;
    info.iterations = iterations;
    info.zeta_nodes = zeta_nodes;
    info.weights = weights;
    info.node_moments = node_moments;
    info.solve_mode = solve_mode;
    info.boundary_solution = boundary_solution;

    function [g, avg, moments] = objective(beta)
        values = zeros(size(zeta_nodes));
        moments = cell(size(zeta_nodes));
        for ii = 1:numel(zeta_nodes)
            a = beta*c+zeta_nodes(ii);
            moments{ii} = stationary_moments( ...
                a, kappa, params.gamma, params.lambda_bar);
            values(ii) = moments{ii}.expected_positive;
        end
        avg = sum(weights.*values);
        g = avg-target;
    end
end
