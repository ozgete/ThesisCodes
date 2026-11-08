function kappa = policy_coefficient(policy, mu_bar, epsilon)
%POLICY_COEFFICIENT Return the idle-side mean-reversion coefficient.
%
%   kappa = policy_coefficient(policy, mu_bar, epsilon)
%
% Service rates are Uniform[mu_bar-epsilon, mu_bar+epsilon].
%
% Supported policies:
%   'TB'  : totally blind, kappa = E[mu^2]/E[mu]
%   'FSF' : fastest-server-first, kappa = mu_min
%
% The function uses the limiting fairness moments identified in the
% heterogeneous-server heavy-traffic models.

    if nargin ~= 3
        error('policy_coefficient requires policy, mu_bar, and epsilon.');
    end
    if ~(isscalar(mu_bar) && isfinite(mu_bar) && mu_bar > 0)
        error('mu_bar must be a positive finite scalar.');
    end
    if ~(isscalar(epsilon) && isfinite(epsilon) && epsilon >= 0 && epsilon < mu_bar)
        error('epsilon must satisfy 0 <= epsilon < mu_bar.');
    end

    if isstring(policy)
        policy = char(policy);
    end
    key = lower(strtrim(policy));

    switch key
        case {'tb', 'totally blind', 'totally_blind', 'blind'}
            kappa = mu_bar + epsilon^2/(3*mu_bar);
        case {'fsf', 'fastest server first', 'fastest-server-first'}
            kappa = mu_bar - epsilon;
        otherwise
            error('Unknown policy "%s". Use ''TB'' or ''FSF''.', policy);
    end
end
