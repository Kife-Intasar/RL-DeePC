function q = assemble_prediction_qp(o,up,yp,uf,form)

if nargin<5, form='RL'; end
c = o.cfg.prediction;
b = o.blocks;
if strcmp(form,'full'), b=o.reference_blocks; end
d = size(b{1},2);
w = o.cfg.weights;
wy = sqrt(c.past_output_weight/(o.p*o.ti));
T = repelem(1+c.tail_tracking*(0:o.N-1)'/max(1,o.N-1),o.p);
[a,G] = FairMath.stateaff(o.anchor,up,yp,o.N,.01);
anchor = a+G*FairMath.vec(uf);
nu = o.m*o.N; ny = o.p*o.N; nup = o.m*o.ti; nyp = o.p*o.ti;
X = [wy*b{3};sqrt(c.proposed_tail_penalty)*T.*b{4}];
target = [wy*FairMath.vec(yp);sqrt(c.proposed_tail_penalty)*T.*anchor];
CF = zeros(nyp+ny,nup+nu+nyp+ny);
CF(1:nyp,nup+nu+(1:nyp)) = wy/w(3)*eye(nyp);
CF(nyp+(1:ny),nup+nu+nyp+(1:ny)) = sqrt(c.proposed_tail_penalty)/w(4)*diag(T);
if strcmp(form,'full')
    K = full_projector_ridge(b,o.geometry.enriched,o.penalties,o.lam,'prediction');
    Ae = [b{1};b{2}]; he=[FairMath.vec(up);FairMath.vec(uf)];
    % Remove redundant equalities without changing the feasible set.
    [U,S,V] = svd(Ae,'econ'); ss=diag(S); r=FairMath.numrank(ss,o.cfg.rank_tol);
    assert(norm(he-U(:,1:r)*(U(:,1:r).'*he),inf)<=o.cfg.solver.acceptance_tol, ...
        'Inconsistent hard prediction inputs');
    he = (U(:,1:r).'*he)./ss(1:r); Ae=V(:,1:r).';
else
    K=o.ridge(); Ae=zeros(0,d); he=zeros(0,1);
    ai=sqrt(c.past_input_weight); af=sqrt(c.future_input_weight);
    X=[X;ai*b{1};af*b{2}];
    target=[target;ai*FairMath.vec(up);af*FairMath.vec(uf)];
    CF=[CF;ai/w(1)*eye(nup),zeros(nup,nu+nyp+ny); ...
        zeros(nu,nup),af/w(2)*eye(nu),zeros(nu,nyp+ny)];
end
q=struct('H',2*(X.'*X+K),'f',-2*X.'*target,'constant',target.'*target, ...
    'A',zeros(0,d),'h',zeros(0,1),'Ae',Ae,'he',he,'d',d,'ny',0, ...
    'U',b{2},'Y',b{4},'ridge',K,'slack_weight',0,'X',X,'target',target,'CF',CF);
end
