function y = log_normcdf(z)
%LOG_NORMCDF Stable logarithm of the standard normal CDF.
%
% Uses erfcx on the left tail and requires no Statistics Toolbox.

    y = zeros(size(z));
    left = (z < 0);

    if any(left(:))
        u = -z(left)/sqrt(2);
        y(left) = log(0.5) + log(erfcx(u)) - 0.5*z(left).^2;
    end

    right = ~left;
    if any(right(:))
        q = 0.5*erfc(z(right)/sqrt(2));
        y(right) = log1p(-q);
    end
end
