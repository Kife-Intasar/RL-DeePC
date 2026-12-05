function P = build_proposed_geometry(P, method, R, bd, rd, W, order)

S = P.tr;
for j = 1:size(S, 1)
    S{j, 2} = FairMath.roll(R, S{j, 1});
end
Wq = FairMath.weighted(FairMath.hankel(S, P.ti, P.N), P.cfg.weights);
G = FairMath.geometry(W, Wq, order, P.mc.(method), P.cfg.rank_tol);
P.geom.(method) = G;
P.red.(method) = R;
P.diag.(method) = FairMath.merge( ...
    FairMath.merge(FairMath.merge(P.era_diag, bd), rd), G.certificates);
end
