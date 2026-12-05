classdef FairCertificates
    
    methods(Static)
        function P = complement_penalty(Uf, Yf, E, C, w)
            assert(min(w)>=0&&norm(E.'*C, 'fro')<=1e-8, 'Invalid complement');
            U = Uf*C;
            Y = Yf*C;
            P = w(1)*eye(size(C, 2))+w(2)*(U.'*U)+w(3)*(Y.'*Y);
        end

        function v = full_projector_penalty(g, Uf, Yf, E, w)
            z = g-E*(E.'*g);
            v = w(1)*norm(z)^2+w(2)*norm(Uf*z)^2+w(3)*norm(Yf*z)^2;
        end

        function a = decomposed_bound(xF, xR, JR, FL, MF, hF, CF, Mw, cF, c0)
            if nargin<10
                c0 = 0;
            end
            F = @(x)norm(MF*x-hF)^2+norm(CF*Mw*x-cF)^2+c0;
            b = norm(xR-xF);
            th = norm(Mw*(xR-xF));
            a1 = 2*norm(MF.'*(MF*xF-hF));
            a2 = norm(MF, 2)^2;
            c1 = 2*norm(CF.'*(CF*Mw*xF-cF));
            c2 = norm(CF, 2)^2;
            dr = JR-F(xR);
            GF = F(xF)-FL;
            assert(GF>=-1e-9, 'Invalid lower bound');
            a = struct('delta_R', dr, 'b', b, 'theta', th, 'G_F', GF, 'a1', a1, 'a2', a2, 'c1', c1, 'c2', c2, 'B_th', ...
                dr+a1*b+a2*b^2+c1*th+c2*th^2+GF, 'B_direct', JR-FL);
        end

        function v = offline_bound(a, Gamma, eh, Dh)
            assert(min([Gamma, eh, Dh])>=0, 'Nonnegative quantities required');
            t = Gamma*eh+Dh;
            v = a.delta_R+a.a1*a.b+a.a2*a.b^2+a.c1*t+a.c2*t^2+a.G_F;
        end

        function v = hessian_bound(xF, xR, JR, FL, H, f, c)
            if nargin<7
                c = 0;
            end
            F = @(x).5*x.'*H*x+f.'*x+c;
            b = norm(xR-xF);
            v = JR-F(xR)+norm(H*xF+f)*b+.5*norm(H, 2)*b^2+F(xF)-FL;
        end

        function [g, z, err] = restore(gF, V, Aeq, beq, Ain, bin, tol)
            if nargin<7
                tol = 1e-8;
            end
            z0 = V.'*gF;
            r = numel(z0);
            opts = optimoptions('quadprog', 'Display', 'off', 'Algorithm', 'interior-point-convex', ...
                'ConstraintTolerance', 1e-10, 'OptimalityTolerance', 1e-10);
            Ae = [];
            Ai = [];
            if ~isempty(beq)
                Ae = Aeq*V;
            end
            if ~isempty(bin)
                Ai = Ain*V;
            end
            [z, ~, flag] = quadprog(eye(r), -z0, Ai, bin, Ae, beq, [], [], [], opts);
            assert(flag>0&&numel(z)==r, 'No accepted restored point; infeasibility not proven');
            g = V*z;
            err = 0;
            if ~isempty(beq)
                err = max(err, norm(Aeq*g-beq, inf));
            end
            if ~isempty(bin)
                err = max([err;Ain*g-bin]);
            end
            assert(err<=tol, 'Restoration residual exceeds tolerance');
        end

        function v = first_action_bound(B, mu, M1, matched, nested)
            assert(matched&&nested&&mu>0&&B>=0, 'Corollary assumptions not supplied');
            v = norm(M1, 2)*sqrt(2*B/mu);
        end

    end
end
