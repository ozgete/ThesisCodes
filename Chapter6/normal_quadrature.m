function [nodes, weights] = normal_quadrature(mean_zeta, std_zeta, n)
%NORMAL_QUADRATURE Gauss-Hermite rule for a normal random variable.
%
% Returns nodes and weights satisfying approximately
%   E[f(Zeta)] = sum_i weights(i)*f(nodes(i)),
% where Zeta ~ N(mean_zeta, std_zeta^2).
%
% Uses the Golub-Welsch construction and requires no toolbox.

    if ~(isscalar(mean_zeta) && isfinite(mean_zeta))
        error('mean_zeta must be finite.');
    end
    if ~(isscalar(std_zeta) && isfinite(std_zeta) && std_zeta >= 0)
        error('std_zeta must be nonnegative and finite.');
    end
    if ~(isscalar(n) && n == floor(n) && n >= 1)
        error('n must be a positive integer.');
    end

    if std_zeta == 0
        nodes = mean_zeta;
        weights = 1;
        return;
    end

    offdiag = sqrt((1:n-1)'/2);
    J = diag(offdiag,1) + diag(offdiag,-1);
    [V,D] = eig(J);
    [x,idx] = sort(diag(D));
    V = V(:,idx);

    gh_weights = sqrt(pi)*(V(1,:)'.^2);
    nodes = mean_zeta + sqrt(2)*std_zeta*x;
    weights = gh_weights/sqrt(pi);
    weights = weights/sum(weights);
end
