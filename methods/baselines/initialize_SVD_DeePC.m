function initialize_SVD_DeePC(o, P, method, l)
% {'C1','C7'}: method-specific initialization from the common protocol.

c = P.cfg;
if strcmp(method, 'C1')
    r = P.rank;
    o.denom = P.ng;
else
    r = FairMath.energy(P.s, c.data_energy, c.rank_tol);
    if o.matched
        r = min(P.rank, size(P.geom.(P.matched).hybrid, 2));
    end
    o.denom = r;
end
o.blocks = cellfun(@(x)x*P.V(:, 1:r), P.blocks, 'UniformOutput', false);
end
