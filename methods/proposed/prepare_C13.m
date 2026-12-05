function P = prepare_C13(P, B, bd, W, order)

[R, rd] = FairMath.irka(P.full, B, P.cfg.surrogate);
P = build_proposed_geometry(P, 'C13', R, bd, rd, W, order);
end
