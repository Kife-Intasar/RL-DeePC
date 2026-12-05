function initialize_C5(o, P, method, l)
% C5: method-specific initialization from the common protocol.

c = P.cfg;
o.na = c.arx.na;
o.nb = c.arx.nb;
X = [];
Y = [];
for j = 1:size(P.tr, 1)
    u = P.tr{j, 1};
    y = P.tr{j, 2};
    for k = max(o.na, o.nb)+1:size(u, 1)
        X(:, end+1) = [FairMath.vec(y(k-1:-1:k-o.na, :));FairMath.vec(u(k-1:-1:k-o.nb, :))];
        Y(:, end+1) = y(k, :).';
    end
end
assert(~isempty(X), 'Insufficient ARX data');
o.theta = FairMath.ridge(X, Y, l);
end
