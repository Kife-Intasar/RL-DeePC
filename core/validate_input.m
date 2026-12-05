function tr = validate_input(d, c)
    tr = segments(d, 'train');
    ti = c.Tini;
    N = c.N;
    assert(sum(cellfun(@(x)size(x, 1), tr(:, 1)))==c.training_samples, 'Training length mismatch');
    assert(all(cellfun(@(x)size(x, 1)>=ti+N&&all(isfinite(x(:))), tr(:))), 'Invalid training segments');
    m = size(tr{1, 1}, 2);
    p = size(tr{1, 2}, 2);
    if isfield(c,'m') && isfield(c,'p')
        assert(m==c.m && p==c.p,'Channel dimensions disagree with manuscript Table 1');
    end
    if isfield(c,'segment_lengths')
        assert(isequal(cellfun(@(v)size(v,1),tr(:,1)).',c.segment_lengths), ...
            'Training segmentation disagrees with manuscript');
    end
    if strcmp(c.task, 'prediction')
        te = segments(d, 'eval');
        assert(sum(cellfun(@(x)size(x, 1), te(:, 1)))==c.evaluation_samples_or_steps, 'Evaluation length mismatch');
        assert(all(cellfun(@(x)size(x, 1)>=ti+N&&all(isfinite(x(:))), te(:))), 'Invalid evaluation segments');
        assert(size(te{1, 1}, 2)==m&&size(te{1, 2}, 2)==p, 'Channel mismatch');
    else
        keys = {'Q', 'R', 'Rdu', 'A', 'B', 'C', 'D', 'x0', 'initial_u', 'initial_y', 'reference', 'val_x0', 'val_initial_u', 'val_initial_y', 'val_reference', 'u_min', 'u_max', 'du_min', 'du_max', 'y_min', 'y_max'};
        assert(all(isfield(d, keys)), 'Missing control fields');
        w = c.stage_cost_identity_weights;
        assert(norm(d.Q-w.Q*eye(p), 'fro')<1e-9&&norm(d.R-w.R*eye(m), 'fro')<1e-9&&norm(d.Rdu-w.R_delta*eye(m), 'fro')<1e-9, ...
            'Physical weight mismatch');
        n = size(d.A, 1);
        assert(isequal(size(d.A), [n n])&&isequal(size(d.B), [n m])&&isequal(size(d.C), [p n])&&isequal(size(d.D), [p m]), ...
            'Plant dimensions mismatch');
        assert(numel(d.x0)==n&&numel(d.val_x0)==n, 'State dimensions mismatch');
        assert(isequal(size(d.reference), [c.evaluation_samples_or_steps, p])&&isequal(size(d.val_reference), size(d.reference)), 'Reference length mismatch');
        assert(isequal(size(d.initial_u), [ti m])&&isequal(size(d.val_initial_u), [ti m])&&isequal(size(d.initial_y), [ti p])&&isequal(size(d.val_initial_y), [ti p]), 'Initial history mismatch');
        % Physical signals and dynamics must be finite; only interval endpoints
        % are allowed to be infinite for unconstrained channels.
        for k = 1:numel(keys)
            v = d.(keys{k});
            assert(isnumeric(v) && isreal(v) && ~any(isnan(v(:))), ...
                'Invalid control field: %s', keys{k});
            if k <= 15
                assert(all(isfinite(v(:))), 'Nonfinite physical field: %s', keys{k});
            end
        end
        for k = 1:3
            names = {'u', 'du', 'y'};
            dims = [m, m, p];
            lo = d.([names{k} '_min']);
            hi = d.([names{k} '_max']);
            assert(ismember(numel(lo), [1, dims(k)]) && ...
                ismember(numel(hi), [1, dims(k)]) && all(lo(:)<=hi(:)), ...
                'Invalid constraint interval: %s', names{k});
            assert(all(lo(:)<inf) && all(hi(:)>-inf), 'Empty interval');
        end
        fields = {'state_bias', 'output_bias', 'process_std', 'measurement_std'};
        dims = [n, p, n, p];
        for k = 1:numel(fields)
            if isfield(d, fields{k})
                v = d.(fields{k});
                assert(isnumeric(v) && isreal(v) && all(isfinite(v(:))) && ...
                    ismember(numel(v), [1, dims(k)]), 'Invalid field: %s', fields{k});
                if k >= 3
                    assert(all(v(:)>=0), 'Negative noise standard deviation');
                end
            end
        end
        if isfield(d, 'noise_seeds')
            seeds = d.noise_seeds(:);
            T = size(d.reference, 1);
            assert(all(ismember([0; 21; 22; 23; 101; 102], seeds)) && ...
                numel(unique(seeds)) == numel(seeds), 'Incomplete or duplicated noise seeds');
            assert(isfield(d, 'process_noise_standard') && ...
                isfield(d, 'measurement_noise_standard'), 'Missing noise arrays');
            assert(isequal(size(d.process_noise_standard), [T, n, numel(seeds)]) && ...
                isequal(size(d.measurement_noise_standard), [T, p, numel(seeds)]), ...
                'Noise array dimensions mismatch');
            assert(all(isfinite(d.process_noise_standard(:))) && ...
                all(isfinite(d.measurement_noise_standard(:))), 'Nonfinite noise arrays');
        end
    end
end
