function g = build_residual_geometry(W, S, order, q, tol)
[~, D, V] = svd(S, 'econ');
surr = diag(D);
r = FairMath.energy(surr,q.energy,tol,max(order,q.min_rank),q.max_rank);
if isfield(q,'principal_factor')
    r = min([FairMath.numrank(surr,tol),q.max_rank,max(0,round(r*q.principal_factor))]);
end
if isfield(q,'forced_principal_rank')
    r = min([FairMath.numrank(surr,tol),q.max_rank,max(0,q.forced_principal_rank)]);
end
cap = size(W,2);
if isfield(q,'total_rank_cap'), cap=min(cap,q.total_rank_cap); end
r=min(r,cap);
P = V(:, 1:r);
[G, rs] = FairMath.resbasis(W, P, min(q.guard_budget,cap-r), tol);
E = [P G];
C = FairMath.resbasis(W, E, min(q.complement_budget,cap-size(E,2)), tol);
H = [E C];
assert(~isempty(E), 'Zero enriched rank');
em = norm(W-S, 'fro');
et = norm(FairMath.res(S, P), 'fro');
ep = norm(FairMath.res(W, P), 'fro');
eg = norm(FairMath.res(W, E), 'fro');
eh = norm(FairMath.res(W, H), 'fro');
rec = norm(FairMath.res(W,P)*G,'fro')^2;
ideal = sum(rs(1:size(G,2)).^2);
B = em+et;
ss = svd(W);
frac = NaN;
if ep>0
    frac = rec/ep^2;
end
d = struct('model', em, 'truncation', et, 'principal', ep, 'projection', eg, 'hybrid', eh, 'B', B, 'B_guard', sqrt(max(0, B^2-rec)), ...
    'guard_recovered_energy', rec, 'guard_optimal_energy',ideal, 'guard_optimality_error',abs(ideal-rec), 'dictionary_frobenius',norm(W,'fro'), 'guard_recovery_fraction', frac, 'equal_rank_svd', norm(ss(size(H, 2)+1:end)), ...
    'orthogonality_error', norm(H.'*H-eye(size(H, 2)), 2), 'guard_identity_error', abs(eg^2-(ep^2-rec)), 'principal_rank', r, ...
    'surrogate_numerical_rank',FairMath.numrank(surr,tol), 'measured_numerical_rank',FairMath.numrank(ss,tol), ...
    'guard_rank', size(G, 2), 'complement_rank', size(C, 2), 'hybrid_dimension', size(H, 2));
g = struct('principal', P, 'guard', G, 'enriched', E, 'complement', C, 'hybrid', H, 'certificates', d);
end
