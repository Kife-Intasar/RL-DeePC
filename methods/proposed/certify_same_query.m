function [a, ok] = certify_same_query(o, F, R, zR, cfg)

a = struct('status','unqualified'); ok = false;
L = blkdiag(o.geometry.hybrid,eye(R.ny));
assert(size(L,1)==numel(F.f) && size(L,2)==numel(R.f),'Lift dimension mismatch');
[xF, af, multipliers] = common_qp(F.H,F.f,F.A,F.h,cfg.solver,F.Ae,F.he,[]);
a.reference_audit = af;
if ~af.accepted, a.status = 'reference not accepted'; return; end
JF = value(F,xF); JRopt = value(R,zR);

mu = o.lam;
if F.ny==0, mu = o.lam/F.d; else, mu = min(mu,F.slack_weight); end
assert(mu>0 && isfinite(mu),'Reference ridge must be positive');
nu = multipliers.eqlin(:); lam = max(multipliers.ineqlin(:),0);
ell = F.f+F.Ae.'*nu+F.A.'*lam;

xLag = -(F.H\ell);
lag = value(F,xLag)+nu.'*(F.Ae*xLag-F.he)+lam.'*(F.A*xLag-F.h);
grad = F.H*xLag+ell;
rawLower = lag-norm(grad)^2/(4*mu);
roundoff = 64*eps*max([1,abs(JF),abs(lag),abs(rawLower)]);
lower = max(0,rawLower-roundoff);
if ~isfinite(lower) || lower>JF+cfg.solver.acceptance_tol
    a.status = 'invalid numerical lower estimate'; return;
end

zw = zR; a.restoration_used = false; a.restoration_audit = struct();
if cfg.certification.restore
    [zz, ar] = common_qp(eye(size(L,2)),-L.'*xF,R.A,R.h, ...
        cfg.solver,R.Ae,R.he,zR);
    a.restoration_audit = ar;
    if ar.accepted, zw = zz; a.restoration_used = true; end
end
xR = L*zw; JR = value(R,zw); FxR = value(F,xR);
W = FairMath.weighted(o.reference_blocks,cfg.weights);
Mw = [W zeros(size(W,1),F.ny)];
K = F.ridge;
if F.ny>0, K = blkdiag(K,F.slack_weight*eye(F.ny)); end
% MF' MF = K, hF = 0. CF Mw x = X g. Cache only invariant norms.
if ~isfield(o.certificate_cache,'a2')
    assert(norm(F.CF*W-F.X,'fro')<=1e-8*max(1,norm(F.X,'fro')), ...
        'Complete residual factor mismatch');
    assert(norm(F.H-2*(K+blkdiag(F.X.'*F.X,zeros(F.ny))),'fro') ...
        <= 1e-8*max(1,norm(F.H,'fro')),'Complete Hessian factor mismatch');
    o.certificate_cache=struct('a2',norm(K,2),'c2',norm(F.CF,2)^2,'Hnorm',norm(F.H,2));
end
dx = xR-xF; b = norm(dx); theta = norm(Mw*dx);
a1 = 2*norm(K*xF);
a2 = o.certificate_cache.a2;
c1 = 2*norm(F.CF.'*(F.X*xF(1:F.d)-F.target));
c2 = o.certificate_cache.c2;
delta = JR-FxR; GF = JF-lower;
Bth = delta+a1*b+a2*b^2+c1*theta+c2*theta^2+GF;
Bhess = delta+norm(F.H*xF+F.f)*b+.5*o.certificate_cache.Hnorm*b^2+GF;
Bdirect = JR-lower;
gF = xF(1:F.d); H = o.geometry.hybrid;
eh = xR(1:F.d)-H*(H.'*gF);
Dh = norm(W*eh); Gamma = sqrt(max(JF,0)/mu);
c = o.geometry.certificates;
Eh = Gamma*c.hybrid+Dh;
Eg = Gamma*c.B_guard+Dh; Eq = Gamma*c.B+Dh;
base = delta+a1*b+a2*b^2+GF;
a.status = 'numerical witness certificate';
a.norm_policy = 'spectral norms cached per fixed proposed controller';
a.reference_value = JF; a.reference_lower_bound = lower;
a.reference_dual_residual = norm(grad);
a.reduced_optimum = JRopt; a.restored_value = JR;
a.delta_R = delta; a.G_F = GF; a.b = b; a.theta = theta;
a.a1 = a1; a.a2 = a2; a.c1 = c1; a.c2 = c2;
a.B_th = Bth; a.B_Hess = Bhess; a.B_direct = Bdirect;
a.E_h = Eh; a.E_guard = Eg; a.E_q = Eq;
a.B_offline = [base+c1*Eh+c2*Eh^2,base+c1*Eg+c2*Eg^2,base+c1*Eq+c2*Eq^2];
a.numerical_difference = JRopt-JF;
a.positive_violation = max(0,JRopt-JF-min([Bth,Bhess,Bdirect]));
tol = cfg.solver.acceptance_tol*max([1,abs(JF),abs(JR),abs(Bth),abs(Bhess)]);
% Finite-residual feasibility is not exact feasibility.
ok = all(isfinite([Bth,Bhess,Bdirect,Eh,Eg,Eq])) && ...
    Bdirect<=min(Bth,Bhess)+tol && theta<=Eh+tol && ...
    Eh<=Eg+tol && Eg<=Eq+tol && JRopt<=JR+tol && a.positive_violation<=tol;
a.matched_objective = struct();
if cfg.certification.matched_objective
    % Objective compatibility is tested using the full objective restricted
    % to the hybrid space, not the independently regularized primary run.
    [zm, am] = common_qp(L.'*F.H*L,L.'*F.f,F.A*L,F.h, ...
        cfg.solver,F.Ae*L,F.he,zR);
    a.matched_objective.audit = am;
    if am.accepted
        xm = L*zm;
        vm = value(F,xm);
        gap = vm-lower;
        a.matched_objective.difference = vm-JF;
        a.matched_objective.upper_bound = gap;
        a.matched_objective.numerical_ordering = vm>=JF-tol;
        if F.ny>0 && gap>=0
            M1 = [F.U(1:o.m,:) zeros(o.m,F.ny)];
            a.matched_objective.first_action_bound = norm(M1,2)*sqrt(gap/mu);
            a.matched_objective.first_action_error = norm(M1*(xm-xF));
        end
    end
end
if ~ok, a.status = 'numerical certificate checks failed'; end
end

function v = value(q,z)
% Residual expression avoids subtraction of large QP constant terms.
x = z(1:q.d);
v = norm(q.X*x-q.target)^2 + x.'*q.ridge*x;
if q.ny>0, v = v+q.slack_weight*norm(z(q.d+1:end))^2; end
end
