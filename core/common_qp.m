function [z, a, multipliers] = common_qp(H, f, A, h, s, Ae, he, z0)
% COMMON_QP Convex quadratic solve and independent Appendix B.4 KKT audit.
if nargin < 6 || isempty(Ae), Ae = zeros(0,numel(f)); end
if nargin < 7 || isempty(he), he = zeros(0,1); end
if nargin < 8 || numel(z0) ~= numel(f), z0 = zeros(numel(f),1); end
if isempty(A), A = zeros(0,numel(f)); end
if isempty(h), h = zeros(0,1); end
H = (H+H.')/2;
algorithm = 'interior-point-convex';
if isfield(s,'algorithm'), algorithm = s.algorithm; end
opts = optimoptions('quadprog','Algorithm',algorithm,'Display','off', ...
    'ConstraintTolerance',s.primal_tol,'OptimalityTolerance',s.dual_tol, ...
    'MaxIterations',s.max_iterations);
if strcmp(algorithm,'interior-point-convex'), z0 = []; end
try
    [z,~,flag,out,multipliers] = quadprog(H,f,A,h,Ae,he,[],[],z0,opts);
catch ME
    z = []; flag = -99; out = struct('message',ME.message); multipliers = struct();
end
req = inf; rin = inf; rdual = inf; rstat = inf; rcomp = inf;
accepted = false;
thresholds = repmat(s.acceptance_tol,1,5);
if numel(z)==numel(f) && all(isfinite(z)) && ...
        isfield(multipliers,'ineqlin') && isfield(multipliers,'eqlin')
    mu = multipliers.ineqlin(:); nu = multipliers.eqlin(:);
    if numel(mu)==numel(h) && numel(nu)==numel(he) && all(isfinite([mu;nu]))
        v = A*z-h;
        req = max([0;abs(Ae*z-he)]);
        rin = max([0;v]);
        rdual = max([0;-mu]);
        rstat = norm(H*z+f+Ae.'*nu+A.'*mu,inf);
        rcomp = max([0;abs(mu.*v)]);
    
        if isfield(s,'relative_kkt') && s.relative_kkt
            thresholds(4) = s.acceptance_tol*max([1,norm(H*z+f,inf),norm(f,inf)]);
            thresholds(5) = s.acceptance_tol*max(1,abs(.5*z.'*H*z+f.'*z));
        end
        accepted = flag>0 && all([req,rin,rdual,rstat,rcomp]<=thresholds);
    end
end
a = struct('accepted',accepted,'solver_status',out.message,'exitflag',flag, ...
    'equality_residual',req,'primal_residual',rin,'dual_residual',rdual, ...
    'stationarity_residual',rstat,'complementarity_residual',rcomp, ...
    'dimension',numel(f),'inequalities',numel(h),'kkt_tolerances',thresholds);
end
