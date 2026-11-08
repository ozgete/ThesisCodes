function [x_star, f_star, info] = golden_section_min(fun, lower, upper, options)
%GOLDEN_SECTION_MIN Toolbox-free bounded scalar minimization.
%
% The final interior candidate is compared with both endpoints, so boundary
% optima are handled explicitly.

    if nargin < 4
        options = struct();
    end
    if ~(isscalar(lower) && isscalar(upper) && isfinite(lower) ...
            && isfinite(upper) && lower < upper)
        error('Require finite lower < upper.');
    end

    tol = get_option(options, 'tolerance', 1e-9);
    maxit = get_option(options, 'max_iterations', 300);

    ratio = (sqrt(5)-1)/2;
    a = lower;
    b = upper;
    c = b-ratio*(b-a);
    d = a+ratio*(b-a);
    fc = fun(c);
    fd = fun(d);

    iterations = 0;
    for iterations = 1:maxit
        if abs(b-a) <= tol*(1+abs(a)+abs(b))
            break;
        end

        if fc <= fd
            b = d;
            d = c;
            fd = fc;
            c = b-ratio*(b-a);
            fc = fun(c);
        else
            a = c;
            c = d;
            fc = fd;
            d = a+ratio*(b-a);
            fd = fun(d);
        end
    end

    x_mid = 0.5*(a+b);
    f_mid = fun(x_mid);
    f_lower = fun(lower);
    f_upper = fun(upper);

    candidate_x = [lower, x_mid, upper];
    candidate_f = [f_lower, f_mid, f_upper];
    [f_star, idx] = min(candidate_f);
    x_star = candidate_x(idx);

    info = struct();
    info.iterations = iterations;
    info.search_interval = [lower, upper];
    info.final_interior_interval = [a, b];
    info.at_lower_boundary = (idx == 1);
    info.at_upper_boundary = (idx == 3);
    info.endpoint_values = [f_lower, f_upper];
end
