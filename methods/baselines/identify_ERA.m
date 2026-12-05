function [R, d] = identify_ERA(tr, c, order)
T = sum(cellfun(@(x)size(x, 1), tr(:, 1)));
m = size(tr{1, 1}, 2);
p = size(tr{1, 2}, 2);
L = min([c.fir_max, max(c.fir_min, floor(T/6)), min(cellfun(@(x)size(x, 1)-1, tr(:, 1)))]);
assert(L>=4, 'Insufficient FIR history');
X = [];
Y = [];
for j = 1:size(tr, 1)
    u = tr{j, 1};
    y = tr{j, 2};
    for k = L+1:size(u, 1)
        X(:, end+1) = FairMath.vec(u(k-1:-1:k-L, :));
        Y(:, end+1) = y(k, :).';
    end
end
theta = FairMath.ridge(X, Y, c.ridge);
a = floor(L/2);
b = L-a;
H0 = zeros(a*p, b*m);
H1 = H0;
for i = 1:a
    for j = 1:b
        ii = (i-1)*p+(1:p);
        jj = (j-1)*m+(1:m);
        H0(ii, jj) = theta(:, (i+j-2)*m+(1:m));
        H1(ii, jj) = theta(:, (i+j-1)*m+(1:m));
    end
end
[U, S, V] = svd(H0, 'econ');
s = diag(S);
r = FairMath.energy(s, c.energy, 1e-10, order, c.max_order);
assert(r>=order, 'ERA rank below surrogate order');
z = sqrt(s(1:r));
A = (U(:, 1:r).'*H1*V(:, 1:r))./z./z.';
rho = max(abs(eig(A)));
if rho>c.pole_clip
    A = A*c.pole_clip/rho;
end
R = struct('A', A, 'B', z.*V(1:m, 1:r).', 'C', U(1:p, 1:r).*z.', 'D', zeros(p, m));
d = struct('fir_order', L, 'era_order', r, 'era_unclipped_radius', rho);
end
