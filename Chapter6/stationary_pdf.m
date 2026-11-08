function p = stationary_pdf(x, a, kappa, gamma, lambda_bar)
%STATIONARY_PDF Evaluate the stationary density of the piecewise OU model.
%
% p(x) is proportional to
%   exp(-(2*a*x+kappa*x^2)/(2*lambda_bar)), x<=0,
%   exp(-(2*a*x+gamma*x^2)/(2*lambda_bar)), x>0.

    mom = stationary_moments(a, kappa, gamma, lambda_bar);

    slope = gamma*ones(size(x));
    slope(x <= 0) = kappa;

    log_p = -mom.log_partition ...
            -(2*a.*x + slope.*x.^2)/(2*lambda_bar);
    p = exp(log_p);
end
