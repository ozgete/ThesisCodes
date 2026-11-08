function y = logsumexp_pair(a, b)
%LOGSUMEXP_PAIR Stable log(exp(a)+exp(b)) for scalar or compatible arrays.

    m = max(a, b);
    y = m + log(exp(a-m) + exp(b-m));
end
