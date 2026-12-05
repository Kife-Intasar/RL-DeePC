function prepare_fair_data(onlycode, datasets, out)
    
    [root, cfg, bc, ~] = setup_scis();
    if nargin<3
        out = fullfile(root, 'local_data', 'fair');
    end
    if ~isfolder(out)
        mkdir(out);
    end
    assert(isfile(onlycode)&&isfile(datasets), 'Both private archives required');
    tmp = tempname;
    mkdir(tmp);
    cl = onCleanup(@()rmdir(tmp, 's'));
    a = fullfile(tmp, 'only');
    b = fullfile(tmp, 'datasets');
    mkdir(a);
    mkdir(b);
    unzip(onlycode, a);
    unzip(datasets, b);
    if isempty(dir(fullfile(b, '**', 'deepc_data_prbs_255_no_yaw_uy_data.csv')))
        z = dir(fullfile(b, '**', 'paper-deepc-2019-for-ijrnl-data-gen.zip'));
        assert(numel(z) == 1, 'Required Nano logs or official nested archive not found');
        b = fullfile(tmp, 'nano_extracted');
        mkdir(b);
        unzip(fullfile(z.folder, z.name), b);
    end
    names = {'silverbox', 'silverbox', 'emps', 'cascaded_tanks', 'ced', 'ced', 'wiener_hammerstein'};
    tests = {'test1', 'test2', 'test', 'test', 'test1', 'test2', 'test'};
    for j = 1:7
        id = sprintf('P%d', j);
        c = bc.(id);
        raw = load(member(a, [names{j} '_official.mat'], 'Prediction'));
        keys = {'train'};
        if j==5||j==6
            keys = {'train1', 'train2', 'extra_train'};
        end
        u = [];
        y = [];
        cuts = [];
        left = c.training_samples;
        for k = 1:numel(keys)
            x = raw.([keys{k} '_u']);
            z = raw.([keys{k} '_y']);
            x = x(:);
            z = z(:);
            n = min(left, numel(x));
            u = [u;x(1:n)];
            y = [y;z(1:n)];
            cuts = [cuts;n];
            left = left-n;
            if left==0
                break;
            end
        end
        assert(left==0, 'Insufficient training samples');
        x = raw.([tests{j} '_u']);
        z = raw.([tests{j} '_y']);
        n = c.evaluation_samples_or_steps;
        d = struct('train_u', u, 'train_y', y, 'train_segment_lengths', cuts, 'eval_u', x(1:n), 'eval_y', z(1:n));
        d.eval_u = d.eval_u(:);
        d.eval_y = d.eval_y(:);
        validate_input(d, c);
        save(fullfile(out, [id '.mat']), '-struct', 'd');
        fprintf('%s prepared\n', id);
    end
    for j = 1:2
        id = sprintf('CL%d', j);
        c = bc.(id);
        ti = c.Tini;
        T = c.training_samples;
        steps = c.evaluation_samples_or_steps;
        if j==1
            t = readtable(member(b, 'deepc_data_prbs_255_no_yaw_uy_data.csv', ''));
            u = t{:, {'ftot', 'omegax', 'omegay', 'omegaz'}};
            y = t{:, {'x', 'y', 'z'}};
            hu = readmatrix(member(b, 'u_data_DeePC_step_up_ave.csv', 'MPC'));
            hy = readmatrix(member(b, 'y_data_DeePC_step_up_ave.csv', 'MPC'));
            r = readmatrix(member(b, 'r_data_DeePC_step_up_ave.csv', 'MPC'));
            hu = hu(:, 2:5);
            hy = hy(:, 2:4);
            r = r(:, 2:4);
        else
            q = load(member(a, 'vsc_hvdc_case.mat', ''));
            q = q.case_data;
            u = q.train_U.';
            y = q.train_Y.';
            hu = q.official_u.';
            hy = q.official_y.';
            r = q.ref_y.';
        end
        u = u(1:T, :);
        y = y(1:T, :);
        hu = hu(1:ti, :);
        hy = hy(1:ti, :);
        r = r(ti+1:ti+steps, :);
        s = FairMath.scale({u, y}, cfg.normalization_std_floor);
        [F, diag] = FairMath.era(FairMath.normalize({u, y}, s), cfg.era, c.surrogate_order);
        x0 = FairMath.state(F, (hu-s.um)./s.us, (hy-s.ym)./s.ys, .01);
        vx = FairMath.state(F, (u(1:ti, :)-s.um)./s.us, (y(1:ti, :)-s.ym)./s.ys, .01);
        B = F.B./s.us;
        D = (s.ys(:).*F.D)./s.us;
        C = s.ys(:).*F.C;
        vr = repmat(y(ti+1:end, :), ceil(steps/(T-ti)), 1);
        vr = vr(1:steps, :);
        [ul, uh] = bounds(u, .05);
        [yl, yh] = bounds(y, .1);
        [dl, dh] = bounds(diff(u), .05);
        w = c.stage_cost_identity_weights;
        m = size(u, 2);
        p = size(y, 2);
        d = struct('train_u', u, 'train_y', y, 'A', F.A, 'B', B, 'C', C, 'D', D, 'state_bias', -B*s.um(:), 'output_bias', ...
            s.ym(:)-D*s.um(:), 'x0', x0, 'initial_u', hu, 'initial_y', hy, 'reference', r, 'val_initial_u', u(1:ti, :), ...
            'val_initial_y', y(1:ti, :), 'val_x0', vx, 'val_reference', vr, 'process_std', zeros(size(F.A, 1), 1), ...
            'measurement_std', .01*s.ys(:), 'u_min', ul(:), 'u_max', uh(:), 'y_min', yl(:), 'y_max', yh(:), 'du_min', dl(:), ...
            'du_max', dh(:), 'Q', w.Q*eye(p), 'R', w.R*eye(m), 'Rdu', w.R_delta*eye(m));
        validate_input(d, c);
        save(fullfile(out, [id '.mat']), '-struct', 'd');
        write_record(fullfile(out, [id '_provenance.mat']), ...
            struct('type', 'NEW ERA affine twin, not original physical plant', 'twin_identification', diag));
        fprintf('%s prepared\n', id);
    end
    for id = {'CL3', 'CL4', 'CL5'}
        src = fullfile(root, 'local_data', 'fair', [id{1} '.mat']);
        dst = fullfile(out, [id{1} '.mat']);
        if ~strcmp(src, dst)&&~isfile(dst)
            copyfile(src, dst);
        end
    end
end

function p = member(root, name, sub)
    f = dir(fullfile(root, '**', name));
    if ~isempty(sub)
        f = f(contains({f.folder}, [filesep sub]));
    end
    assert(numel(f)==1, 'Expected exactly one archive member %s', name);
    p = fullfile(f.folder, f.name);
end

function [lo, hi] = bounds(x, margin)
    a = margin*max(1, max(x, [], 1)-min(x, [], 1));
    lo = min(x, [], 1)-a;
    hi = max(x, [], 1)+a;
end
