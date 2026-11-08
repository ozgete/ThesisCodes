function [beta_star, info] = solve_beta_target(target, zeta, policy, params, options)
%SOLVE_BETA_TARGET Solve a stationary congestion target by bisection.
%
% Required params fields:
%   lambda_bar, mu_bar, epsilon, gamma
%
% Optional options fields:
%   beta_lower       default -4
%   beta_upper       default  4
%   beta_floor       default -50
%   beta_ceiling     default  50
%   tolerance        default 1e-10
%   max_iterations   default 200
%   expand_bracket   default true
%   solve_mode       'minimum_feasible' (default) or 'equality'
%
% In minimum_feasible mode the function returns
%
%   inf { beta in [beta_floor,beta_ceiling] :
%         E[Xi^+ | zeta,beta] <= target }.
%
% Thus, if the target is already met at beta_floor, beta_floor is returned
% as a boundary solution. Equality mode instead requires an exact root.

    if nargin < 5
        options = struct();
    end
    validate_params(params);
    if ~(isscalar(target) && isfinite(target) && target > 0)
        error('target must be a positive finite scalar.');
    end
    if ~(isscalar(zeta) && isfinite(zeta))
        error('zeta must be a finite scalar.');
    end

    kappa = policy_coefficient(policy, params.mu_bar, params.epsilon);
    c = sqrt(params.lambda_bar*params.mu_bar);

    lo = get_option(options, 'beta_lower', -4);
    hi = get_option(options, 'beta_upper', 4);
    beta_floor = get_option(options, 'beta_floor', -50);
    beta_ceiling = get_option(options, 'beta_ceiling', 50);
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

    lo = max(lo, beta_floor);
    hi = min(hi, beta_ceiling);
    if ~(lo < hi)
        error('The beta bracket must satisfy beta_lower < beta_upper.');
    end

    [g_lo, m_lo] = objective(lo);
    [g_hi, m_hi] = objective(hi);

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
                [g_lo, m_lo] = objective(lo);
                changed = true;
            end

            if g_hi > 0 && hi < beta_ceiling
                hi = min(beta_ceiling, hi+width);
                [g_hi, m_hi] = objective(hi);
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
        [~, final_mom] = objective(beta_star);
        iterations = 0;
        boundary_solution = true;
    elseif abs(g_lo) <= tol
        beta_star = lo;
        final_mom = m_lo;
        iterations = 0;
    elseif abs(g_hi) <= tol
        beta_star = hi;
        final_mom = m_hi;
        iterations = 0;
    else
        if ~(g_lo >= 0 && g_hi <= 0)
            if g_hi > 0
                error(['The target is infeasible up to beta_ceiling=%.6g. ' ...
                       'At that point E[Xi^+]-target=%.6g.'], ...
                       beta_ceiling, g_hi);
            end
            error(['An equality root is not bracketed on [%.6g, %.6g]. ' ...
                   'Endpoint residuals are %.6g and %.6g.'], ...
                   lo, hi, g_lo, g_hi);
        end

        iterations = 0;
        for iterations = 1:maxit
            mid = 0.5*(lo+hi);
            [g_mid, m_mid] = objective(mid);

            if abs(g_mid) <= tol || 0.5*(hi-lo) <= tol
                lo = mid;
                hi = mid;
                final_mom = m_mid;
                break;
            end

            if g_mid > 0
                lo = mid;
            else
                hi = mid;
            end
            final_mom = m_mid;
        end

        beta_star = 0.5*(lo+hi);
        a_star = beta_star*c+zeta;
        final_mom = stationary_moments( ...
            a_star, kappa, params.gamma, params.lambda_bar);
    end

    info = struct();
    info.policy = policy;
    info.kappa = kappa;
    info.zeta = zeta;
    info.target = target;
    info.beta = beta_star;
    info.a = beta_star*c+zeta;
    info.moments = final_mom;
    info.iterations = iterations;
    info.final_error = final_mom.expected_positive-target;
    info.bracket = [lo, hi];
    info.solve_mode = solve_mode;
    info.boundary_solution = boundary_solution;

    function [g, moments] = objective(beta)
        a = beta*c+zeta;
        moments = stationary_moments( ...
            a, kappa, params.gamma, params.lambda_bar);
        g = moments.expected_positive-target;
    end
end

function validate_params(params)
    required = {'lambda_bar','mu_bar','epsilon','gamma'};
    for i = 1:numel(required)
        if ~isfield(params, required{i})
            error('Missing params.%s.', required{i});
        end
    end
end
