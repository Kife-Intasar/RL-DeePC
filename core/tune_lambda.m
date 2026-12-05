function [best, records] = tune_lambda(evaluate, cfg)
    t = cfg.tuning;
    records = struct('exponent', {}, 'lambda_value', {}, 'loss', {}, 'scenario_losses', {}, 'status', {});
    for e = t.coarse_exponents(:).'
        one(e);
    end
    best = pick();
    if isempty(best)
        return;
    end
    base = best.exponent;
    for a = t.refinement_offsets(:).'
        one(min(t.max_exponent, max(t.min_exponent, base+a)));
    end
    best = pick();
    function one(e)
        if any([records.exponent]==e)
            return;
        end
        vals = [];
        loss = NaN;
        status = 'incomplete/rejected';
        try
            vals = evaluate(10^e);
            if ~isempty(vals)&&all(isfinite(vals))
                loss = mean(vals);
                status = 'accepted';
            end
        catch ME
            status = [ME.identifier ': ' ME.message];
        end
        records(end+1) = struct('exponent', e, 'lambda_value', 10^e, 'loss', loss, 'scenario_losses', vals, 'status', status);
    end

    function b = pick()
        b = [];
        ix = find(isfinite([records.loss]));
        if ~isempty(ix)
            [~, q] = sortrows([[records(ix).loss].', [records(ix).exponent].'], [1 2]);
            b = records(ix(q(1)));
        end
    end

end
