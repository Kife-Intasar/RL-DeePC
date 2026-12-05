function P = apply_component_ablation(P,id,variant,arm)

base=P.geom.(id); nominal=P.mc.(id); q=nominal;
W=FairMath.weighted(P.blocks,P.cfg.weights);
S=P.tr;
for j=1:size(S,1), S{j,2}=FairMath.roll(P.red.(id),S{j,1}); end
Wq=FairMath.weighted(FairMath.hankel(S,P.ti,P.N),P.cfg.weights);
c=base.certificates; target=c.hybrid_dimension;
order=size(P.red.(id).A,1);
if strcmp(variant,'surrogate_only')
    q.guard_budget=0; q.complement_budget=0;
elseif strcmp(variant,'no_guard')
    q.guard_budget=0;
elseif strcmp(variant,'no_complement')
    q.complement_budget=0;
elseif strcmp(variant,'no_complement_penalty')
    q.complement_penalties=zeros(3,1);
elseif ~strcmp(variant,'no_tail')
    error('Unknown component ablation');
end
if ismember(variant,{'surrogate_only','no_guard','no_complement'})
    keepGuard=min(c.guard_rank,q.guard_budget);
    keepComp=min(c.complement_rank,q.complement_budget);
    q.forced_principal_rank=max(1,target-keepGuard-keepComp);
    q.total_rank_cap=target;
    gA=build_residual_geometry(W,Wq,order,q,P.cfg.rank_tol);
    dA=size(gA.hybrid,2);
    qF=nominal;
    if dA<target
        qF.forced_principal_rank=max(1,dA-c.guard_rank-c.complement_rank);
        qF.total_rank_cap=dA;
        gF=build_residual_geometry(W,Wq,order,qF,P.cfg.rank_tol);
    else
        gF=base;
    end
else
    gA=base; gF=base; qF=nominal;
end
if strcmp(arm,'variant')
    P.geom.(id)=gA; P.mc.(id)=q;
    if strcmp(variant,'no_tail')
        P.cfg.control.tail_tracking=0;
        P.cfg.prediction.tail_tracking=0;
        P.cfg.prediction.proposed_tail_penalty=0;
    end
else
    P.geom.(id)=gF; P.mc.(id)=qF;
end
P.diag.(id)=FairMath.merge(P.diag.(id),P.geom.(id).certificates);
P.ablation=struct('variant',variant,'arm',arm,'nominal_rank',target, ...
    'variant_rank',size(gA.hybrid,2),'reference_rank',size(gF.hybrid,2), ...
    'rank_matched',size(gA.hybrid,2)==size(gF.hybrid,2), ...
    'policy','reallocate removed slots to principal, then rebuild reference at attainable rank');
end
