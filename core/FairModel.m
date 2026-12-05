classdef FairModel < handle
    properties
        method
        cfg
        ti
        N
        m
        p
        lam
        blocks
        denom
        geometry
        penalties
        anchor
        matched
        hard
        data
        online
        U
        s
        w
        sizes
        columns
        threshold
        last_end = -inf
        events
        diagnostics
        cache
        R
        theta
        na
        nb
        reference_blocks
        certificate_cache = struct()
        previous_primal = []
        last_prediction_audit
    end
    methods
        function o = FairModel(P, method, l)
            o.method = method;
            o.cfg = P.cfg;
            o.ti = P.ti;
            o.N = P.N;
            o.m = P.m;
            o.p = P.p;
            o.lam = l;
            o.matched = ~isempty(P.matched);
            o.data = ismember(method, {'C1', 'C7', 'C9', 'C10', 'C13', 'C14'});
            o.hard = ismember(method, {'C1', 'C9'});
            o.online = ismember(method, {'C9', 'C10'});
            o.diagnostics = struct();
            o.cache = struct();
            o.events = struct('query', {}, 'accepted', {}, 'metric', {}, 'previous_metric', {}, 'threshold', {}, 'rank', {});
            switch method
                case 'C4'
                    initialize_C4(o, P, method, l);
                case 'C5'
                    initialize_C5(o, P, method, l);
                case 'C8'
                    initialize_C8(o, P, method, l);
                case {'C1', 'C7'}
                    initialize_SVD_DeePC(o, P, method, l);
                case {'C9', 'C10'}
                    initialize_online_DeePC(o, P, method, l);
                case {'C13', 'C14'}
                    initialize_RL_DeePC(o, P, method, l);
                otherwise
                    error('Unknown method %s', method);
            end
        end

        function r = keep(o, s)
            if strcmp(o.method, 'C9')
                r = FairMath.numrank(s, o.cfg.rank_tol);
            else
                r = FairMath.energy(s, o.cfg.data_energy, o.cfg.rank_tol);
            end
        end

        function v = metric(o, s)
            r = o.keep(s);
            v = 0;
            if r>0
                v = s(r);
            end
        end

        function refresh(o)
            r = o.keep(o.s);
            assert(r>0, 'Zero retained rank');
            M = (o.U(:, 1:r).*o.s(1:r).')./o.w;
            o.blocks = mat2cell(M, o.sizes, r).';
            o.denom = r;
            if strcmp(o.method, 'C9')
                o.denom = o.columns;
            end
        end

        function update(o, u, y, k)
            L = o.ti+o.N;
            if ~o.online||size(u, 1)<L||mod(k, o.cfg.update_period)~=0||k<=o.last_end
                return;
            end
            o.last_end = k;
            b = FairMath.hankel({u(end-L+1:end, :), y(end-L+1:end, :)}, o.ti, o.N);
            v = o.w.*vertcat(b{:});
            a = o.U.'*v;
            res = v-o.U*a;
            res = res-o.U*(o.U.'*res);
            nr = norm(res);
            r0 = numel(o.s);
            if nr>eps*max(1, norm(v))*numel(v)&&size(o.U, 2)<numel(v)
                Q = [o.U, res/nr];
                K = [diag(o.s), a;zeros(1, r0), nr];
            else
                Q = o.U;
                K = [diag(o.s), a];
            end
            [U, S, ~] = svd(K, 'econ');
            s = diag(S);
            r = FairMath.numrank(s, o.cfg.rank_tol);
            metric = o.metric(s);
            prev = o.metric(o.s);
            accept = r>0&&metric>=o.threshold;
            if accept
                o.U = Q*U(:, 1:r);
                o.s = s(1:r);
                o.columns = o.columns+1;
                o.refresh();
                o.cache = struct();
            end
            o.events(end+1) = struct('query', k, 'accepted', accept, 'metric', metric, 'previous_metric', prev, ...
                'threshold', o.threshold, 'rank', size(o.blocks{1}, 2));
        end

        function P = ridge(o)
            d = size(o.blocks{1}, 2);
            if isempty(o.geometry)||o.matched
                P = o.lam/o.denom*eye(d);
                return;
            end
            r = size(o.geometry.enriched, 2);
            s = size(o.geometry.complement, 2);
            P = zeros(d);
            P(1:r, 1:r) = o.lam/r*eye(r);
            if s>0
                U = o.blocks{2}(:, r+1:end);
                Y = o.blocks{4}(:, r+1:end);
                a = o.penalties;
                P(r+1:end, r+1:end) = (o.lam/s+a(1))*eye(s)+a(2)*(U.'*U)+a(3)*(Y.'*Y);
            end
        end

        function y = arx(o, u, y, uf)
            for k = 1:size(uf, 1)
                v = o.theta*[FairMath.vec(y(end:-1:end-o.na+1, :));FairMath.vec(u(end:-1:end-o.nb+1, :))];
                y = [y;v.'];
                u = [u;uf(k, :)];
            end
            y = y(end-size(uf, 1)+1:end, :);
        end

        function [c, G] = affine(o, u, y, N)
            switch o.method
                case 'C4'
                    [c, G] = FairMath.stateaff(o.R, u, y, N, o.lam);
                case 'C8'
                    n = (o.m+o.p)*o.ti;
                    c = o.theta(:, 1:n)*[FairMath.vec(u(end-o.ti+1:end, :));FairMath.vec(y(end-o.ti+1:end, :))];
                    G = o.theta(:, n+1:end);
                case 'C5'
                    c = FairMath.vec(o.arx(u, y, zeros(N, o.m)));
                    if ~isfield(o.cache, 'G')
                        G = zeros(N*o.p, N*o.m);
                        for j = 1:N*o.m
                            v = zeros(N*o.m, 1);
                            v(j) = 1;
                            G(:, j) = FairMath.vec(o.arx(u, y, FairMath.unvec(v, o.m)))-c;
                        end
                        o.cache.G = G;
                    else
                        G = o.cache.G;
                    end
                otherwise
                    error('Not an affine predictor');
            end
        end

        function y = predict(o, up, yp, uf)
            if ismember(o.method,{'C13','C14'}) && ~o.matched && ...
                    (o.cfg.certification.enabled || o.cfg.certification.fallback || strcmp(o.cfg.certification.form,'full'))
                [y,o.last_prediction_audit] = prediction_algorithm2(o,up,yp,uf);
                return;
            end
            if ~o.data
                if strcmp(o.method, 'C5')
                    y = o.arx(up, yp, uf);
                else
                    [c, G] = o.affine(up, yp, o.N);
                    y = FairMath.unvec(c+G*FairMath.vec(uf), o.p);
                end
                return;
            end
            b = o.blocks;
            c = o.cfg;
            pc = c.prediction;
            a = pc.past_input_weight;
            f = pc.future_input_weight;
            w = pc.past_output_weight/(o.p*o.ti);
            d = size(b{1}, 2);
            if o.hard
                if ~isfield(o.cache, 'J')
                    E = [b{1};b{2}];
                    [U, S, V] = svd(E);
                    ss = diag(S);
                    r = FairMath.numrank(ss, c.rank_tol);
                    J = (V(:, 1:r)./ss(1:r).')*U(:, 1:r).';
                    Z = V(:, r+1:end);
                    X = [sqrt(w)*b{3};sqrt(o.lam/o.denom)*eye(d)];
                    F = zeros(0, size(X, 1));
                    if ~isempty(Z)
                        XZ = X*Z;
                        F = pinv(XZ, c.rank_tol*norm(XZ, 2));
                    end
                    o.cache = struct('E', E, 'J', J, 'Z', Z, 'X', X, 'F', F);
                end
                q = o.cache;
                target = [FairMath.vec(up);FairMath.vec(uf)];
                base = q.J*target;
                rhs = [sqrt(w)*FairMath.vec(yp);zeros(d, 1)];
                g = base+q.Z*(q.F*(rhs-q.X*base));
                res = norm(q.E*g-target, inf);
                stat = norm(q.Z.'*(q.X.'*(q.X*g-rhs)), inf);
                tol = c.solver.acceptance_tol;
                assert(res<=tol*max(1, norm(target, inf))&&stat<=tol*max(1, norm(q.X.'*rhs, inf)), 'Hard prediction residual');
                y = FairMath.unvec(b{4}*g, o.p);
                return;
            end
            if ~isfield(o.cache, 'L')
                X = [sqrt(a)*b{1};sqrt(w)*b{3};sqrt(f)*b{2}];
                T = repelem(1+pc.tail_tracking*(0:o.N-1)'/max(1, o.N-1), o.p);
                if ~isempty(o.anchor)&&~o.matched
                    X = [X;sqrt(pc.proposed_tail_penalty)*T.*b{4}];
                end
                H = X.'*X+o.ridge();
                [R, flag] = chol(H);
                if flag==0
                    L = R\(R.'\X.');
                else
                    L = pinv(H, c.rank_tol*norm(H, 2))*X.';
                end
                rel = norm(H*L-X.', inf)/max(1, norm(X.', inf));
                assert(all(isfinite(L(:)))&&rel<=c.solver.acceptance_tol, 'Prediction solve residual');
                o.cache.L = b{4}*L;
                o.cache.T = T;
            end
            v = [sqrt(a)*FairMath.vec(up);sqrt(w)*FairMath.vec(yp);sqrt(f)*FairMath.vec(uf)];
            if ~isempty(o.anchor)&&~o.matched
                [a0, G] = FairMath.stateaff(o.anchor, up, yp, o.N, .01);
                v = [v;sqrt(pc.proposed_tail_penalty)*o.cache.T.*(a0+G*FairMath.vec(uf))];
            end
            y = FairMath.unvec(o.cache.L*v, o.p);
        end

    end
end
