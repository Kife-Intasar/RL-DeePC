function [R, d] = reduce_BT(F, r, c, tol)
assert(max(abs(eig(F.A)))<1, 'BT requires stability');
S = FairMath.psdfactor(dlyap(F.A, F.B*F.B.'));
T = FairMath.psdfactor(dlyap(F.A.', F.C.'*F.C));
[U, D, V] = svd(T.'*S, 'econ');
h = diag(D);
assert(r<=numel(h)&&h(r)>tol*h(1), 'Insufficient balanced rank');
Vr = (S*V(:, 1:r))./sqrt(h(1:r)).';
Wr = (T*U(:, 1:r))./sqrt(h(1:r)).';
A = Wr.'*F.A*Vr;
assert(max(abs(eig(A)))<1, 'Unstable BT');
R = struct('A', A, 'B', Wr.'*F.B, 'C', F.C*Vr, 'D', F.D);
biorth = norm(Wr.'*Vr-eye(r),'fro');
assert(biorth<=1e-8,'BT biorthogonality failed');
minimal = numel(h)>=size(F.A,1) && h(size(F.A,1))>tol*h(1);
separated = r==numel(h) || h(r)-h(r+1)>tol*h(1);
d = struct('hsv', h, 'hsv_energy_order', FairMath.energy(h, c.hsv_energy, tol), 'bt_biorthogonality', norm(Wr.'*Vr-eye(r), 'fro'), ...
    'bt_tail_bound', 2*sum(h(r+1:end)), 'bt_classical_bound_admissible',minimal&&separated);
end
