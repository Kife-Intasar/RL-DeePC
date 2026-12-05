function [K, mu] = full_projector_ridge(blocks, enriched, penalties, lambda, mode)

ng = size(blocks{1},2);
mu = lambda;
if strcmp(mode,'prediction'), mu = lambda/ng; end
assert(mu>0 && all(penalties>=0),'Positive reference ridge required');
E = enriched;
Up = FairMath.res(blocks{2},E);
Yp = FairMath.res(blocks{4},E);
K = (mu+penalties(1))*eye(ng) - penalties(1)*(E*E.') ...
    + penalties(2)*(Up.'*Up) + penalties(3)*(Yp.'*Yp);
K = (K+K.')/2;
end
