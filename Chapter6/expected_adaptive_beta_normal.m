function out = expected_adaptive_beta_normal(target, policy, params, zeta_mean, zeta_sd, options)
%EXPECTED_ADAPTIVE_BETA_NORMAL Exact E[beta^*(Zeta)] for normal Zeta.
%
% The state-dependent operational rule is
%
%   beta^*(zeta) = max(0, (a_star-zeta)/c),
%
% where c=sqrt(lambda_bar*mu_bar) and a_star is the unique drift-shift
% value satisfying E[Xi^+]=target without the beta>=0 boundary.
%
% If Zeta ~ N(zeta_mean,zeta_sd^2), then
%
%   E[beta^*(Zeta)]
%   = ((a_star-zeta_mean) Phi(d) + zeta_sd phi(d))/c,
%
% with d=(a_star-zeta_mean)/zeta_sd.

    if nargin < 6
        options = struct();
    end
    if ~(isscalar(zeta_mean) && isfinite(zeta_mean))
        error('zeta_mean must be a finite scalar.');
    end
    if ~(isscalar(zeta_sd) && isfinite(zeta_sd) && zeta_sd >= 0)
        error('zeta_sd must be a nonnegative finite scalar.');
    end

    root_options = options;
    root_options.solve_mode = 'equality';
    root_options.beta_floor = get_option(options, 'root_beta_floor', -50);
    root_options.beta_lower = get_option(options, 'root_beta_lower', -4);
    root_options.beta_ceiling = get_option(options, 'root_beta_ceiling', 50);
    root_options.beta_upper = get_option(options, 'root_beta_upper', 4);

    [beta_at_zero, root_info] = solve_beta_target( ...
        target, 0, policy, params, root_options);

    c = sqrt(params.lambda_bar*params.mu_bar);
    a_star = beta_at_zero*c;
    gap = a_star-zeta_mean;

    if zeta_sd == 0
        expected_beta = max(gap,0)/c;
        d = NaN;
    else
        d = gap/zeta_sd;
        Phi = 0.5*erfc(-d/sqrt(2));
        phi = exp(-0.5*d^2)/sqrt(2*pi);
        expected_beta = (gap*Phi+zeta_sd*phi)/c;
    end

    out = struct();
    out.policy = policy;
    out.target = target;
    out.zeta_mean = zeta_mean;
    out.zeta_sd = zeta_sd;
    out.c = c;
    out.a_star = a_star;
    out.beta_at_zero = beta_at_zero;
    out.expected_beta = expected_beta;
    out.standardized_gap = d;
    out.root_info = root_info;
end
