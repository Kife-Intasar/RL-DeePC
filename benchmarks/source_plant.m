function P = source_plant(caseid)
    
    switch caseid
        case 'CL3'
            K = zeros(10);
            Cdam = K;
            for i = 2:10
                v = zeros(10, 1);
                v(i) = 1;
                v(i-1) = -1;
                K = K+1.2*(v*v.');
                Cdam = Cdam+.3*(v*v.');
            end
            A = eye(20)+.1*[zeros(10), eye(10);-K, -Cdam];
            rho = max(abs(eig(A)));
            if rho>=.995
                A = A/(1.03*rho);
            end
            B = zeros(20, 2);
            B(11, 1) = .1;
            B(end, 2) = .1;
            I = eye(20);
            C = I([1 3 7 10], :);
            bounds = [-2 2 -1.5 1.5 -.35 .35];
            noise = [.002 .003];
        case 'CL4'
            A = [.96 .08 0 0 0 0;-.10 .90 .05 0 0 0;0 -.05 .94 .08 0 0;0 0 -.10 .89 .05 0;0 0 0 -.04 .97 .05;0 0 0 0 -.06 .95];
            B = [.04 0;0 .03;.02 .01;0 .04;.01 0;0 .03];
            I = eye(6);
            C = I([1 3 5], :);
            bounds = [-1 1 -1 1 -.15 .15];
            noise = [.001 .0025];
        case 'CL5'
            A = .92*eye(12)+diag(.03*ones(11, 1), 1)+diag(.03*ones(11, 1), -1);
            A(1, end) = .02;
            A(end, 1) = .02;
            rho = max(abs(eig(A)));
            if rho>=.995
                A = A/(1.02*rho);
            end
            B = zeros(12, 3);
            B([2 6 10], 1) = .08;
            B([3 7 11], 2) = .07;
            B([4 8 12], 3) = .06;
            B = .12*B;
            I = eye(12);
            C = I([2 5 8 11], :);
            bounds = [0 5 -.7 .7 -.4 .4];
            noise = [.002 .004];
        otherwise
            error('Only CL3–CL5 have source-derived plant matrices');
    end
    P = struct('A', A, 'B', B, 'C', C, 'D', zeros(size(C, 1), size(B, 2)), 'bounds', bounds, 'noise_std', noise, 'x0', ...
        zeros(size(A, 1), 1));
end
