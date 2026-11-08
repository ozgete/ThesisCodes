function out = kappa_sensitivity(b, kappa, gamma, lambda_bar)
%KAPPA_SENSITIVITY Stationary mean and analytic partial derivatives.
%
% Returns M(b;kappa), dM/db and dM/dkappa from the stationary density.
% Uses E[(Xi^-)^2] = (lambda_bar*P(Xi<0)+b*E[Xi^-])/kappa
% and E[Xi^2 1(Xi>0)] = (lambda_bar*P(Xi>0)-b*E[Xi^+])/gamma.

    mom = stationary_moments(b, kappa, gamma, lambda_bar);
    M = mom.expected_positive;
    I = mom.expected_negative;

    neg_second = (lambda_bar*mom.weight_negative+b*I)/kappa;
    pos_second = (lambda_bar*mom.weight_positive-b*M)/gamma;
    % Near the extreme tails the integration-by-parts representations
    % may suffer harmless roundoff cancellation.
    neg_second = max(0, neg_second);
    pos_second = max(0, pos_second);
    covar = pos_second-M*(M-I);

    out = struct();
    out.M = M;
    out.expected_negative_second = neg_second;
    out.covariance = covar;
    out.dM_dkappa = M*neg_second/(2*lambda_bar);
    out.dM_db = -covar/lambda_bar;
end
