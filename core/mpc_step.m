function [uf, yf, e, a] = mpc_step(o, s, up, yp, ref, data, cfg)

uf = []; yf = []; e = [];
t = tic;
proposed = ismember(o.method,{'C13','C14'}) && ~o.matched;
form='RL';
if proposed, form=cfg.certification.form; end
q = assemble_control_qp(o,s,up,yp,ref,data,cfg,form);
[z,a,mu] = common_qp(q.H,q.f,q.A,q.h,cfg.solver,q.Ae,q.he,o.previous_primal);
a.ordinary_s = toc(t);
a.fallback_s = 0;
a.certificate_s = 0;
a.fallback_used = false;
a.certified = false;
a.certificate = struct();
a.form = form;
if ~ismember(o.method,{'C13','C14'}), a.form = 'baseline'; end
if ~a.accepted && proposed && strcmp(form,'RL') && cfg.certification.fallback
    t = tic;
    F = assemble_control_qp(o,s,up,yp,ref,data,cfg,'full');
    [zf,af] = common_qp(F.H,F.f,F.A,F.h,cfg.solver,F.Ae,F.he,[]);
    
    a.reduced_exitflag = a.exitflag;
    names = fieldnames(af);
    for i = 1:numel(names), a.(names{i}) = af.(names{i}); end
    a.fallback_s = toc(t);
    a.fallback_used = true;
    a.form = 'full';
    q = F; z = zf;
else
    a.reduced_exitflag = a.exitflag;
end
if ~a.accepted, o.previous_primal = []; return; end
if ~a.fallback_used
    o.previous_primal = z;
else
    o.previous_primal = [];
end
uf = FairMath.unvec(q.u0+q.U*z(1:q.d),q.m);
yf = FairMath.unvec(q.y0+q.Y*z(1:q.d),q.p);
e = FairMath.unvec(z(q.d+1:end),q.p);
if proposed && strcmp(form,'RL') && ~a.fallback_used && cfg.certification.enabled
    t = tic;
    try
        F = assemble_control_qp(o,s,up,yp,ref,data,cfg,'full');
        [a.certificate,a.certified] = certify_same_query(o,F,q,z,cfg);
    catch ME
        a.certificate = struct('status',['certificate failed: ' ME.message]);
    end
    a.certificate_s = toc(t);
end
end
