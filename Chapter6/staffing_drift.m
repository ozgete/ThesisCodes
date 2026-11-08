function a = staffing_drift(beta, zeta, lambda_bar, mu_bar)
%STAFFING_DRIFT Compute a(beta,zeta) in the diffusion drift.
%
%   a = beta*sqrt(lambda_bar*mu_bar) + zeta.
%
% The diffusion is written as
%   dXi = sigma dW + [-a + kappa Xi^- - gamma Xi^+] dt.

    if ~(isscalar(lambda_bar) && isfinite(lambda_bar) && lambda_bar > 0)
        error('lambda_bar must be a positive finite scalar.');
    end
    if ~(isscalar(mu_bar) && isfinite(mu_bar) && mu_bar > 0)
        error('mu_bar must be a positive finite scalar.');
    end
    a = beta .* sqrt(lambda_bar * mu_bar) + zeta;
end
