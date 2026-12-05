function q = assemble_control_qp(o, s, up, yp, ref, data, cfg, form)
    % Appendix E.1: complete condensed QP including signed output slack.
    if nargin < 8, form = 'RL'; end
    N = size(ref, 1);
    m = o.m;
    p = o.p;
    nu = N*m;
    ny = N*p;
    c = cfg.control;
    us = repmat(s.us(:), N, 1);
    ys = repmat(s.ys(:), N, 1);
    um = repmat(s.um(:), N, 1);
    ym = repmat(s.ym(:), N, 1);
    un = (up-s.um)./s.us;
    yn = (yp-s.ym)./s.ys;
    if o.data
        b = o.blocks;
        if strcmp(form,'full')
            b = o.reference_blocks;
        end
        U = us.*b{2};
        Y = ys.*b{4};
        d = size(U, 2);
        u0 = um;
        y0 = ym;
        ai = sqrt(c.past_input_weight/(m*o.ti));
        ay = sqrt(c.past_output_weight/(p*o.ti));
        M = [ai*b{1};ay*b{3}];
        t = [ai*FairMath.vec(un);ay*FairMath.vec(yn)];
        if strcmp(form,'full')
            P = full_projector_ridge(b,o.geometry.enriched,o.penalties,o.lam,'control');
        else
            P = o.ridge();
        end
    else
        [c0, G] = o.affine(un, yn, N);
        U = diag(us);
        Y = ys.*G;
        d = nu;
        u0 = um;
        y0 = ys.*c0+ym;
        M = zeros(0, d);
        t = zeros(0, 1);
        P = zeros(d);
    end
    D = eye(nu);
    if nu>m
        D = D-diag(ones(nu-m, 1), -m);
    end
    prev = [up(end, :).';zeros(nu-m, 1)];
    Q = repelem(1+c.tail_tracking*(0:N-1)'/max(N-1, 1), p).*kron(eye(N), rootpsd(data.Q));
    R = kron(eye(N), rootpsd(data.R));
    S = kron(eye(N), rootpsd(data.Rdu));
    X = [M;Q*Y;R*U;S*D*U];
    b = [t;Q*(FairMath.vec(ref)-y0);-R*u0;S*(prev-D*u0)];
    H = blkdiag(2*(X.'*X+P), 2*c.slack_weight*eye(ny));
    f = [-2*X.'*b;zeros(ny, 1)];
    C = [U, zeros(nu, ny);D*U, zeros(nu, ny);Y, eye(ny)];
    off = [u0;D*u0-prev;y0];
    lo = [tile(data.u_min, N, m);tile(data.du_min, N, m);tile(data.y_min, N, p)]-off;
    hi = [tile(data.u_max, N, m);tile(data.du_max, N, m);tile(data.y_max, N, p)]-off;
    A = [C(isfinite(hi), :);-C(isfinite(lo), :)];
    h = [hi(isfinite(hi));-lo(isfinite(lo))];
    q = struct('H',H,'f',f,'constant',b.'*b,'A',A,'h',h, ...
        'Ae',zeros(0,d+ny),'he',zeros(0,1),'d',d,'ny',ny, ...
        'U',U,'Y',Y,'u0',u0,'y0',y0,'m',m,'p',p, ...
        'ridge',P,'slack_weight',c.slack_weight,'X',X,'target',b);
    
    if o.data && strcmp(form,'full')
        w = cfg.weights;
        nup = m*o.ti; nyp = p*o.ti;
        CF = zeros(size(X,1),nup+nu+nyp+ny);
        CF(1:nup,1:nup) = ai/w(1)*eye(nup);
        CF(nup+(1:nyp),nup+nu+(1:nyp)) = ay/w(3)*eye(nyp);
        j = nup+nyp;
        CF(j+(1:ny),nup+nu+nyp+(1:ny)) = Q*diag(ys)/w(4);
        j = j+ny;
        CF(j+(1:nu),nup+(1:nu)) = R*diag(us)/w(2);
        j = j+nu;
        CF(j+(1:nu),nup+(1:nu)) = S*D*diag(us)/w(2);
        q.CF = CF;
    end
end

function R = rootpsd(A)
    [V, D] = eig((A+A.')/2);
    s = diag(D);
    assert(min(s)>=-1e-10, 'Indefinite cost');
    R = (V.*sqrt(max(s, 0)).')*V.';
end

function v = tile(x, N, d)
    x = x(:);
    if isscalar(x)
        x = repmat(x, d, 1);
    end
    assert(numel(x)==d);
    v = repmat(x, N, 1);
end
