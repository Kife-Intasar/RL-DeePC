function [y,a] = prediction_algorithm2(o,up,yp,uf)

cfg=o.cfg;
form=cfg.certification.form;
t=tic;
q=assemble_prediction_qp(o,up,yp,uf,form);
[z,a]=common_qp(q.H,q.f,q.A,q.h,cfg.solver,q.Ae,q.he,[]);
a.fallback_used=false; a.certified=false; a.form=form; a.certificate=struct();
a.ordinary_s=toc(t); a.fallback_s=0; a.certificate_s=0;
if ~a.accepted && strcmp(form,'RL') && cfg.certification.fallback
    t=tic; ordinary=a.ordinary_s;
    q=assemble_prediction_qp(o,up,yp,uf,'full');
    [z,a]=common_qp(q.H,q.f,q.A,q.h,cfg.solver,q.Ae,q.he,[]);
    a.fallback_used=true; a.certified=false; a.form='full'; a.certificate=struct();
    a.ordinary_s=ordinary; a.fallback_s=toc(t); a.certificate_s=0;
end
assert(a.accepted,'Prediction QP rejected');
y=FairMath.unvec(q.Y*z,o.p);
if strcmp(form,'RL') && ~a.fallback_used && cfg.certification.enabled
    t=tic;
    try
        F=assemble_prediction_qp(o,up,yp,uf,'full');
        [a.certificate,a.certified]=certify_same_query(o,F,q,z,cfg);
    catch ME
        a.certificate=struct('status',['certificate failed: ' ME.message]);
    end
    a.certificate_s=toc(t);
end
end
