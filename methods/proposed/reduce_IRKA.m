function [R, d] = reduce_IRKA(F, B, c)
r = size(B.A, 1);
n = size(F.A, 1);
m = size(F.B, 2);
p = size(F.C, 1);
R = B;
it = 0;
if r==n
    R = F;
    [v, g] = FairMath.h2(F, R);
    d = struct('h2_error', v, 'stationarity', norm(g, inf), 'stationarity_pass', norm(g, inf)<=c.stationarity_threshold, ...
        'irka_iterations', 0, 'irka_status', 'full order');
    return;
end
for it = 1:c.irka_iterations
    try
        [T, D] = eig(R.A);
        poles = diag(D);
        Ti = inv(T);
        V = zeros(n, r);
        W = V;
        for j = 1:r
            z = 1e7;
            if abs(poles(j))>1e-7
                z = 1/poles(j);
            end
            V(:, j) = (z*eye(n)-F.A)\(F.B*Ti(j, :).');
            W(:, j) = (z*eye(n)-F.A.')\(F.C.'*R.C*T(:, j));
        end
        V = FairMath.realspan(V, r);
        W = FairMath.realspan(W, r);
        M = W.'*V;
        if cond(M)>1e10
            break;
        end
        W = W/M.';
        A = W.'*F.A*V;
        if max(abs(eig(A)))>=1
            break;
        end
        R = struct('A', A, 'B', W.'*F.B, 'C', F.C*V, 'D', F.D);
        z = eig(A);
        [~, ix] = sortrows([real(z), imag(z)]);
        [~, iy] = sortrows([real(poles), imag(poles)]);
        if norm(z(ix)-poles(iy))/max(1, norm(poles))<c.irka_shift_tol
            break;
        end
    catch
        break;
    end
end
starts = {R, B};
names = {'IRKA', 'BT'};
cand = {};
cost = [];
grad = [];
labels = {};
for j = 1:2
    S = starts{j};
    [v, g] = FairMath.h2(F, S);
    cand{end+1} = S;
    cost(end+1) = v;
    grad(end+1) = norm(g, inf);
    labels{end+1} = names{j};
    try
        opts = optimoptions('lsqnonlin', 'Display', 'off', 'MaxFunctionEvaluations', c.refine_max_nfev, 'FunctionTolerance', ...
            c.refine_tol, 'StepTolerance', c.refine_tol, 'OptimalityTolerance', c.refine_tol, 'Algorithm', ...
            'trust-region-reflective');
        z = lsqnonlin(@(v)FairMath.h2fun(v, F, r, m, p), FairMath.pack(S), [], [], opts);
        S = FairMath.unpack(z, r, m, p, F.D);
        if max(abs(eig(S.A)))<1
            [v, g] = FairMath.h2(F, S);
            cand{end+1} = S;
            cost(end+1) = v;
            grad(end+1) = norm(g, inf);
            labels{end+1} = [names{j} '_refined'];
        end
    catch ME
        warning('IRKA refinement: %s', ME.message);
    end
end
ix = find(isfinite(cost)&isfinite(grad));
assert(~isempty(ix), 'No finite IRKA candidate');
ok = ix(grad(ix)<=c.stationarity_threshold);
if isempty(ok)
    [~, k] = min(grad(ix));
    j = ix(k);
else
    [~, k] = min(cost(ok));
    j = ok(k);
end
R = cand{j};
d = struct('h2_error', cost(j), 'stationarity', grad(j), 'stationarity_pass', ~isempty(ok), 'irka_iterations', it, 'irka_status', ...
    labels{j});
end
