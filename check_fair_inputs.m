function ok = check_fair_inputs(folder)
    [root, ~, bc, ~] = setup_scis();
    if nargin<1
        folder = fullfile(root, 'local_data', 'fair');
    end
    ids = fieldnames(bc);
    ok = true;
    for j = 1:numel(ids)
        id = ids{j};
        try
            [d, path] = load_case(folder, id);
            validate_input(d, bc.(id));
            fprintf('%s OK %s\n', id, path);
        catch ME
            ok = false;
            fprintf('%s BLOCKED: %s\n', id, ME.message);
        end
    end
end
