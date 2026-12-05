function [st, raw] = evaluate_method(P, method, l, data, isPrediction, seed)
    c = P.cfg;
    ti = P.ti;
    N = P.N;
    s = P.scale;
    m = P.m;
    p = P.p;
    times = [];
    events = [];
    if isPrediction
        tr = data;
        total = sum(cellfun(@(x)size(x, 1)-ti-N+1, tr(:, 1)));
        assert(total>0&&all(cellfun(@(x)size(x, 1)>=ti+N, tr(:, 1))), 'No prediction queries');
        raw.predictions = zeros(total, N, p);
        raw.truth = raw.predictions;
        raw.segment = zeros(total, 1);
        raw.start = raw.segment;
        raw.coefficient_dimension = raw.segment;
        times = zeros(total, 1);
        raw.query_audits = cell(total,1);
        ss = 0;
        first = 0;
        n = 0;
        jj = 0;
        for j = 1:size(tr, 1)
            o = FairModel(P, method, l);
            u = tr{j, 1};
            y = tr{j, 2};
            un = (u-s.um)./s.us;
            yn = (y-s.ym)./s.ys;
            for k = ti:size(u, 1)-N
                jj = jj+1;
                t = tic;
                o.update(un(1:k, :), yn(1:k, :), k-ti);
                pred = o.predict(un(k-ti+1:k, :), yn(k-ti+1:k, :), un(k+1:k+N, :));
                times(jj) = toc(t);
                raw.query_audits{jj} = o.last_prediction_audit;
                if isstruct(o.last_prediction_audit)
                    times(jj)=max(0,times(jj)-o.last_prediction_audit.fallback_s-o.last_prediction_audit.certificate_s);
                end
                pred = pred.*s.ys+s.ym;
                assert(all(isfinite(pred(:))), 'Nonfinite prediction');
                truth = y(k+1:k+N, :);
                err = pred-truth;
                ss = ss+sum(err(:).^2);
                first = first+sum(err(1, :).^2);
                n = n+numel(err);
                raw.predictions(jj, :, :) = reshape(pred, 1, N, p);
                raw.truth(jj, :, :) = reshape(truth, 1, N, p);
                raw.segment(jj) = j-1;
                raw.start(jj) = k;
                if o.data
                    raw.coefficient_dimension(jj) = size(o.blocks{1}, 2);
                    if isstruct(o.last_prediction_audit) && strcmp(o.last_prediction_audit.form,'full')
                        raw.coefficient_dimension(jj)=size(o.reference_blocks{1},2);
                    end
                end
            end
            if ~isempty(o.events)
                events = [events, o.events];
            end
        end
        st = struct('loss', sqrt(ss/n), 'first_rmse', sqrt(first/(jj*p)), 'completed', true, 'windows', jj, 'diagnostics', ...
            o.diagnostics, 'events', events, 'timing_ms', timing(times), 'mean_coefficient_dimension', ...
            mean(raw.coefficient_dimension));
        raw.latency_s = times;
        return;
    end
    o = FairModel(P, method, l);
    hu = data.initial_u;
    hy = data.initial_y;
    x = data.x0(:);
    ref = data.reference;
    steps = size(ref, 1);
    A = data.A;
    B = data.B;
    C = data.C;
    D = data.D;
    bias = getv(data, 'output_bias', zeros(p, 1));
    aff = getv(data, 'state_bias', zeros(size(A, 1), 1));
    if isfield(data, 'noise_seeds')&&any(data.noise_seeds==seed)
        idx = find(data.noise_seeds==seed, 1);
        w = data.process_noise_standard(:, :, idx);
        v = data.measurement_noise_standard(:, :, idx);
    else
        rng(seed, 'twister');
        w = randn(size(A, 1), steps).';
        v = randn(p, steps).';
    end
    w = double(seed~=0)*w.*getv(data, 'process_std', 0).';
    v = double(seed~=0)*v.*getv(data, 'measurement_std', 0).';
    U = zeros(steps, m);
    Y = zeros(steps, p);
    obs = Y;
    pred = Y;
    slack = Y;
    aud = struct([]);
    times = zeros(steps, 1);
    cost = 0;
    exceed = 0;
    input_exceedance = 0;
    slew_exceedance = 0;
    max_input_violation = 0;
    max_slew_violation = 0;
    max_output_violation = 0;
    jj = 0;
    for k = 1:steps
        t = tic;
        o.update((hu-s.um)./s.us, (hy-s.ym)./s.ys, k-1);
        r = ref(k:min(steps, k+N-1), :);
        r = [r;repmat(r(end, :), N-size(r, 1), 1)];
        [uf, yf, e, a] = mpc_step(o, s, hu(end-ti+1:end, :), hy(end-ti+1:end, :), r, data, c);
        times(k) = max(0,toc(t)-a.fallback_s-a.certificate_s);
        aud(k) = a;
        if ~a.accepted
            break;
        end
        u = uf(1, :).';
        y = C*x+D*u+bias;
        ym = y+v(k, :).';
        du = u-hu(end, :).';
        x = A*x+B*u+aff+w(k, :).';
        err = y-ref(k, :).';
        cost = cost+err.'*data.Q*err+u.'*data.R*u+du.'*data.Rdu*du;
        uv = interval_violation(u,data.u_min,data.u_max);
        dv = interval_violation(du,data.du_min,data.du_max);
        yv = interval_violation(y,data.y_min,data.y_max);
        input_exceedance = input_exceedance+(uv>1e-6);
        slew_exceedance = slew_exceedance+(dv>1e-6);
        exceed = exceed+(yv>1e-6);
        max_input_violation=max(max_input_violation,uv);
        max_slew_violation=max(max_slew_violation,dv);
        max_output_violation=max(max_output_violation,yv);
        U(k, :) = u.';
        Y(k, :) = y.';
        obs(k, :) = ym.';
        pred(k, :) = yf(1, :);
        slack(k, :) = e(1, :);
        hu = [hu;u.'];
        hy = [hy;ym.'];
        jj = k;
    end
    ok = jj==steps;
    rmse = NaN;
    if ok
        rmse = sqrt(mean((Y(:)-ref(:)).^2));
    else
        cost = NaN;
    end
    times = times(1:numel(aud));
    st = struct('loss', cost, 'completed', ok, 'accepted_steps', jj, 'steps', steps, 'tracking_rmse', rmse, ...
        'output_exceedance_steps', exceed,'input_exceedance_steps',input_exceedance, ...
        'slew_exceedance_steps',slew_exceedance,'max_input_violation',max_input_violation, ...
        'max_slew_violation',max_slew_violation,'max_output_violation',max_output_violation, ...
        'audit', aud, 'fallback_count', sum([aud.fallback_used]), ...
        'certified_count', sum([aud.certified]), 'fallback_s', sum([aud.fallback_s]), ...
        'certificate_s', sum([aud.certificate_s]), 'timing_ms', timing(times), 'diagnostics', o.diagnostics, 'events', ...
        o.events);
    raw = struct('u', U(1:jj, :), 'y', Y(1:jj, :), 'measured_y', obs(1:jj, :), 'first_prediction', pred(1:jj, :), 'first_slack', ...
        slack(1:jj, :), 'reference', ref, 'latency_s', times, 'process_noise', w, 'measurement_noise', v);
end

function v = interval_violation(x,lo,hi)
    v = max([0;lo(:)-x(:);x(:)-hi(:)]);
end

function x = getv(d, k, def)
    x = def;
    if isfield(d, k)
        x = d.(k);
    end
    x = x(:);
end

function a = timing(t)
    t = 1000*t(:);
    a = struct('mean', mean(t), 'p95', linear_quantile(t, .95), 'maximum', max(t));
end
