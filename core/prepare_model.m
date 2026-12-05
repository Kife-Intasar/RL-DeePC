function P = prepare_model(tr, bc, cfg, mc, methods, matched, scale)
    % Offline structural preparation, independent of selected lambda.
    if nargin<7
        scale = FairMath.scale(tr, cfg.normalization_std_floor);
    end
    P = struct('cfg', cfg, 'mc', mc, 'ti', bc.Tini, 'N', bc.N, 'scale', scale, 'matched', matched, 'geom', struct(), 'red', ...
        struct(), 'diag', struct());
    P.tr = FairMath.normalize(tr, scale);
    P.blocks = FairMath.hankel(P.tr, P.ti, P.N);
    P.ng = size(P.blocks{1}, 2);
    W = FairMath.weighted(P.blocks, cfg.weights);
    P.m = size(tr{1, 1}, 2);
    P.p = size(tr{1, 2}, 2);
    if any(ismember(methods, {'C4', 'C13', 'C14'}))
        [P.full, P.era_diag] = FairMath.era(P.tr, cfg.era, bc.surrogate_order);
    end
    if any(ismember(methods, {'C13', 'C14'}))
        [B, bd] = FairMath.bt(P.full, bc.surrogate_order, ...
            cfg.surrogate, cfg.rank_tol);

        if ismember('C13', methods)
            P = prepare_C13(P, B, bd, W, bc.surrogate_order);
        end
        if ismember('C14', methods)
            P = prepare_C14(P, B, bd, W, bc.surrogate_order);
        end
    end
    if any(ismember(methods, {'C1', 'C7'}))
        [~, S, V] = svd(W, 'econ');
        P.s = diag(S);
        P.rank = FairMath.numrank(P.s, cfg.rank_tol);
        P.V = V(:, 1:P.rank);
    end
    if any(ismember(methods, {'C9', 'C10'}))
        [U, S, ~] = svd(W, 'econ');
        s = diag(S);
        r = FairMath.numrank(s, cfg.rank_tol);
        P.onlineU = U(:, 1:r);
        P.onlineS = s(1:r);
    end
end
