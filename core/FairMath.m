classdef FairMath
    methods(Static)
        function v = vec(x)
            v = reshape(x.', [], 1);
        end

        function x = unvec(v, p)
            x = reshape(v, p, []).';
        end

        function s = scale(tr, floorv)
            u = vertcat(tr{:, 1});
            y = vertcat(tr{:, 2});
            s.um = mean(u, 1);
            s.ym = mean(y, 1);
            s.us = std(u, 1, 1);
            s.ys = std(y, 1, 1);
            s.us(s.us<=floorv) = 1;
            s.ys(s.ys<=floorv) = 1;
        end

        function tr = normalize(tr, s)
            for i = 1:size(tr, 1)
                tr{i, 1} = (tr{i, 1}-s.um)./s.us;
                tr{i, 2} = (tr{i, 2}-s.ym)./s.ys;
            end
        end

        function b = hankel(tr, ti, N)
            b = cell(1, 4);
            L = ti+N;
            for j = 1:size(tr, 1)
                u = tr{j, 1};
                y = tr{j, 2};
                m = size(u, 2);
                p = size(y, 2);
                n = size(u, 1)-L+1;
                assert(n>0 && size(u, 1)==size(y, 1), 'Invalid segment');
                U = zeros(m*L, n);
                Y = zeros(p*L, n);
                for k = 1:L
                    U((k-1)*m+(1:m), :) = u(k:k+n-1, :).';
                    Y((k-1)*p+(1:p), :) = y(k:k+n-1, :).';
                end
                a = {U(1:m*ti, :), U(m*ti+1:end, :), Y(1:p*ti, :), Y(p*ti+1:end, :)};
                for k = 1:4
                    b{k} = [b{k}, a{k}];
                end
            end
        end

        function W = weighted(b, w)
            W = vertcat(w(1)*b{1}, w(2)*b{2}, w(3)*b{3}, w(4)*b{4});
        end

        function r = numrank(s, tol)
            r = 0;
            if ~isempty(s)&&s(1)>0
                r = sum(s>tol*s(1));
            end
        end

        function r = energy(s, e, tol, lo, hi)
            if nargin<4
                lo = 0;
            end
            if nargin<5
                hi = inf;
            end
            n = FairMath.numrank(s, tol);
            r = 0;
            if n>0
                k = find(cumsum(s(1:n).^2)/sum(s(1:n).^2)>=e, 1);
                if isempty(k)
                    k = n;
                end
                r = min([n, hi, max(k, lo)]);
            end
        end

        function T = ridge(X, Y, l, tol)
            if nargin<4
                tol = 1e-10;
            end
            [U, S, V] = svd(X, 'econ');
            s = diag(S);
            k = numel(s);
            U = U(:, 1:k);
            V = V(:, 1:k);
            if l>0
                a = s./(s.^2+l);
            else
                a = zeros(size(s));
                i = s>tol*s(1);
                a(i) = 1./s(i);
            end
            T = ((Y*V).*a.')*U.';
        end

        function R = res(W, V)
            R = W-(W*V)*V.';
        end

        function [Q, s] = resbasis(W, V, k, tol)
            [~, S, Z] = svd(FairMath.res(W, V), 'econ');
            s = diag(S);
            r = min([k, sum(s>tol*norm(W, 2)), size(W, 2)-size(V, 2)]);
            Q = Z(:, 1:r);
            if r>0
                [Q, ~] = qr(Q-V*(V.'*Q), 0);
                [Q, ~] = qr(Q-V*(V.'*Q), 0);
            end
        end

        function g = geometry(W, S, order, q, tol)
            g = build_residual_geometry(W, S, order, q, tol);
        end

        function [y, x] = roll(R, u, x)
            if nargin<3
                x = zeros(size(R.A, 1), 1);
            end
            y = zeros(size(u, 1), size(R.C, 1));
            for k = 1:size(u, 1)
                v = u(k, :).';
                y(k, :) = (R.C*x+R.D*v).';
                x = R.A*x+R.B*v;
            end
        end

        function x = state(R, u, y, l)
            n = size(R.A, 1);
            p = size(R.C, 1);
            O = zeros(size(u, 1)*p, n);
            P = eye(n);
            for k = 1:size(u, 1)
                O((k-1)*p+(1:p), :) = R.C*P;
                P = R.A*P;
            end
            y0 = FairMath.roll(R, u);
            M = [O;sqrt(l)*eye(n)];
            v = [FairMath.vec(y-y0);zeros(n, 1)];
            x = pinv(M, 1e-10*norm(M, 2))*v;
            [~, x] = FairMath.roll(R, u, x);
        end

        function [c, G] = stateaff(R, u, y, N, l)
            m = size(R.B, 2);
            p = size(R.C, 1);
            x = FairMath.state(R, u, y, l);
            c = FairMath.vec(FairMath.roll(R, zeros(N, m), x));
            G = zeros(N*p, N*m);
            mark = cell(N, 1);
            mark{1} = R.D;
            P = R.B;
            for k = 2:N
                mark{k} = R.C*P;
                P = R.A*P;
            end
            for i = 1:N
                for j = 1:i
                    G((i-1)*p+(1:p), (j-1)*m+(1:m)) = mark{i-j+1};
                end
            end
        end

        function [R, d] = era(tr, c, order)
            [R, d] = identify_ERA(tr, c, order);
        end

        function S = psdfactor(P)
            [V, D] = eig((P+P.')/2);
            S = V.*sqrt(max(diag(D), 0)).';
        end

        function [R, d] = bt(F, r, c, tol)
            [R, d] = reduce_BT(F, r, c, tol);
        end

        function [cost, g] = h2(F, R)
            n = size(F.A, 1);
            E = blkdiag(F.A, R.A);
            B = [F.B;R.B];
            C = [F.C, -R.C];
            P = dlyap(E, B*B.');
            Q = dlyap(E.', C.'*C);
            a = 2*Q*E*P;
            b = 2*Q*B;
            c = -2*C*P;
            cost = trace(C*P*C.');
            g = [FairMath.vec(a(n+1:end, n+1:end));FairMath.vec(b(n+1:end, :));FairMath.vec(c(:, n+1:end))];
        end

        function v = pack(R)
            v = [FairMath.vec(R.A);FairMath.vec(R.B);FairMath.vec(R.C)];
        end

        function R = unpack(v, r, m, p, D)
            R = struct('A', FairMath.unvec(v(1:r*r), r), 'B', FairMath.unvec(v(r*r+1:r*r+r*m), m), 'C', ...
                FairMath.unvec(v(r*r+r*m+1:end), r), 'D', D);
            assert(size(R.C, 1)==p);
        end

        function g = h2fun(v, F, r, m, p)
            R = FairMath.unpack(v, r, m, p, F.D);
            rho = max(abs(eig(R.A)));
            if rho>=1
                g = ones(size(v))*1e3*(1+rho);
                return;
            end
            try
                [~, g] = FairMath.h2(F, R);
                if any(~isfinite(g))
                    g = ones(size(v))*1e6;
                end
            catch
                g = ones(size(v))*1e6;
            end
        end

        function Q = realspan(V, r)
            X = [];
            for j = 1:size(V, 2)
                a = real(V(:, j));
                b = imag(V(:, j));
                if norm(a)>1e-13
                    X = [X a];
                end
                if norm(b)>1e-13
                    X = [X b];
                end
            end
            [U, S, ~] = svd(X, 'econ');
            s = diag(S);
            assert(numel(s)>=r&&s(r)>1e-12*s(1), 'Deficient rational Krylov basis');
            Q = U(:, 1:r);
        end

        function [R, d] = irka(F, B, c)
            [R, d] = reduce_IRKA(F, B, c);
        end

        function d = merge(a, b)
            d = a;
            f = fieldnames(b);
            for j = 1:numel(f)
                d.(f{j}) = b.(f{j});
            end
        end

    end
end
