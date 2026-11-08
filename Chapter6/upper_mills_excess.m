function e = upper_mills_excess(z)
%UPPER_MILLS_EXCESS Compute phi(z)/Phi(-z) - z stably.
%
% This is the positive conditional mean, in standard-deviation units, of
% a N(-z,1) random variable truncated to (0,infinity).

    e = zeros(size(z));
    large = (z > 8);

    if any(large(:))
        u = z(large);
        % Asymptotic expansion of the upper inverse Mills ratio minus z.
        e(large) = 1./u - 2./u.^3 + 10./u.^5 - 74./u.^7 + 706./u.^9;
    end

    regular = ~large;
    if any(regular(:))
        u = z(regular);
        ratio = sqrt(2/pi) ./ erfcx(u/sqrt(2));
        e(regular) = ratio - u;
    end
end
