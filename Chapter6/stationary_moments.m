function out = stationary_moments(a, kappa, gamma, lambda_bar)
%STATIONARY_MOMENTS Stationary moments of the piecewise OU diffusion.
%
% The SDE is
%   dXi(t) = sqrt(2*lambda_bar) dW(t)
%            + [-a + kappa Xi(t)^- - gamma Xi(t)^+] dt.
%
% For x<0, the drift is -a-kappa*x.
% For x>0, the drift is -a-gamma*x.
%
% Output fields include:
%   prob_positive       P(Xi>0)
%   expected_positive   E[Xi^+]
%   expected_negative   E[Xi^-]
%   mean                E[Xi]
%   abandonment_rate    gamma*E[Xi^+]
%   weight_negative, weight_positive
%   conditional_positive_mean, conditional_negative_magnitude
%   log_partition       log of the stationary-density normalizing integral

    validate_positive_scalar(kappa, 'kappa');
    validate_positive_scalar(gamma, 'gamma');
    validate_positive_scalar(lambda_bar, 'lambda_bar');
    if ~(isscalar(a) && isfinite(a))
        error('a must be a finite scalar.');
    end

    sigma = sqrt(2*lambda_bar);
    s_neg = sqrt(lambda_bar/kappa);
    s_pos = sqrt(lambda_bar/gamma);

    z_neg = a/sqrt(kappa*lambda_bar);
    z_pos = a/sqrt(gamma*lambda_bar);

    % Unnormalized masses of the two Gaussian pieces.
    log_I_neg = 0.5*z_neg^2 + 0.5*log(2*pi) + log(s_neg) ...
                + log_normcdf(z_neg);
    log_I_pos = 0.5*z_pos^2 + 0.5*log(2*pi) + log(s_pos) ...
                + log_normcdf(-z_pos);

    log_Z = logsumexp_pair(log_I_neg, log_I_pos);
    w_neg = exp(log_I_neg-log_Z);
    w_pos = exp(log_I_pos-log_Z);

    % Conditional truncated-normal moments.
    cond_pos = s_pos * upper_mills_excess(z_pos);
    cond_neg = s_neg * upper_mills_excess(-z_neg);

    e_pos = w_pos * cond_pos;
    e_neg = w_neg * cond_neg;

    out = struct();
    out.a = a;
    out.kappa = kappa;
    out.gamma = gamma;
    out.lambda_bar = lambda_bar;
    out.sigma = sigma;
    out.s_neg = s_neg;
    out.s_pos = s_pos;
    out.z_neg = z_neg;
    out.z_pos = z_pos;
    out.log_I_neg = log_I_neg;
    out.log_I_pos = log_I_pos;
    out.log_partition = log_Z;
    out.weight_negative = w_neg;
    out.weight_positive = w_pos;
    out.prob_positive = w_pos;
    out.conditional_positive_mean = cond_pos;
    out.conditional_negative_magnitude = cond_neg;
    out.expected_positive = e_pos;
    out.expected_negative = e_neg;
    out.mean = e_pos-e_neg;
    out.abandonment_rate = gamma*e_pos;
end

function validate_positive_scalar(x, name)
    if ~(isscalar(x) && isfinite(x) && x > 0)
        error('%s must be a positive finite scalar.', name);
    end
end
