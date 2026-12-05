function initialize_C8(o, P, method, l)
% C8: method-specific initialization from the common protocol.

c = P.cfg;
b = P.blocks;
X = [b{1};b{3};b{2}];
o.theta = FairMath.ridge(X, b{4}, l, c.rank_tol);
Z = X*X.';
ss = svd(Z);
o.diagnostics = struct('mode', 'paper_spc', 'moment_rank', FairMath.numrank(ss, c.rank_tol), 'moment_rows', size(X, 1), 'windows', ...
    size(X, 2), 'moment_residual', norm((b{4}-o.theta*X)*X.', 'fro'), 'lambda_used', l);
end
