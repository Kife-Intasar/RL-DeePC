function y = linear_quantile(x, p)
    x = sort(x(:));
    if isempty(x)
        y = NaN;
        return;
    end
    t = 1+(numel(x)-1)*p;
    i = floor(t);
    j = ceil(t);
    y = x(i)+(t-i)*(x(j)-x(i));
end
