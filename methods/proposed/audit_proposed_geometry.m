function report = audit_proposed_geometry(P, method)

assert(ismember(method, {'C13', 'C14'}), 'Unknown proposed method');
g = P.geom.(method);
d = g.certificates;
q = P.mc.(method);
W = FairMath.weighted(P.blocks, P.cfg.weights);
E = g.enriched;
C = g.complement;
H = g.hybrid;
tol = 1e-8;
scale = max(1, norm(W, 'fro'));
report = struct();
report.geometry_pass = ...
    norm(H.'*H-eye(size(H, 2)), 2) <= tol && ...
    size(g.guard, 2) <= q.guard_budget && ...
    size(C, 2) <= q.complement_budget && ...
    d.projection <= d.principal + tol*scale && ...
    d.hybrid <= d.projection + tol*scale && ...
    d.principal <= d.B + tol*scale && ...
    d.projection <= d.B_guard + tol*scale && ...
    d.guard_identity_error <= tol*scale^2 && ...
    d.guard_optimality_error <= tol*scale^2 && ...
    d.equal_rank_svd <= d.hybrid + tol*scale && ...
    norm(g.principal.'*g.guard,'fro')<=tol;

% Check the restricted complement penalty against its full-space identity.
a = (1:size(C, 2)).';
if isempty(a)
    residual = 0;
else
    M = FairCertificates.complement_penalty(P.blocks{2}, P.blocks{4}, E, C, ...
        q.complement_penalties);
    value = a.'*M*a;
    fullValue = FairCertificates.full_projector_penalty(C*a, P.blocks{2}, ...
        P.blocks{4}, E, q.complement_penalties);
    residual = abs(value-fullValue)/max(1, abs(fullValue));
end
report.penalty_relative_error = residual;
report.penalty_pass = residual <= tol;
report.certificates = d;
if d.dictionary_frobenius>0
    report.normalized = [d.model d.truncation d.projection d.hybrid d.B_guard]/d.dictionary_frobenius;
else
    report.normalized = nan(1,5);
end
report.spectral_radius = max(abs(eig(P.red.(method).A)));
report.stability_pass = report.spectral_radius < 1;
report.geometry_pass = report.geometry_pass && report.stability_pass;
report.stationarity_pass = true;
if strcmp(method, 'C13')
    [~, gradient] = FairMath.h2(P.full, P.red.C13);
    report.stationarity = norm(gradient, inf);
    report.stationarity_pass = isfinite(report.stationarity) && ...
        report.stationarity <= P.cfg.surrogate.stationarity_threshold;
end
end
