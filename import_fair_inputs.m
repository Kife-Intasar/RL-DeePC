function imported = import_fair_inputs(source, varargin)
  
    [root, ~, bc, ~] = setup_scis();
    p = inputParser;
    addParameter(p, 'Cases', {'CL1'});
    addParameter(p, 'OutputDir', fullfile(root, 'local_data', 'fair'));
    addParameter(p, 'Overwrite', false);
    parse(p, varargin{:});
    op = p.Results;
    ids = op.Cases;
    if ischar(ids)||isstring(ids)
        ids = cellstr(ids);
    end
    if isequal(ids, {'all'})
        ids = fieldnames(bc);
    end
    assert(all(ismember(ids, fieldnames(bc))), 'Unknown benchmark');
    source = char(source);
    tmp = tempname;
    mkdir(tmp);
    clean = onCleanup(@()rmdir(tmp, 's'));
    if isfolder(source)
        folder = source;
        archive_hash = '';
    else
        assert(isfile(source), 'Input archive not found');
        archive_hash = filehash(source);
        folder = fullfile(tmp, 'extracted');
        mkdir(folder);
        unzip(source, folder);
    end
    out = op.OutputDir;
    if ~isfolder(out)
        mkdir(out);
    end
    imported = {};
    for j = 1:numel(ids)
        id = ids{j};
        dst = fullfile(out, [id '.mat']);
        if isfile(dst)&&~op.Overwrite
            fprintf('%s already exists; skipped.\n', id);
            continue;
        end
        f = dir(fullfile(folder, '**', [id '.mat']));
        if isempty(f)
            f = dir(fullfile(folder, '**', [id '.npz']));
        end
        assert(numel(f)==1, 'Expected one prepared input for %s', id);
        src = fullfile(f.folder, f.name);
        [~, ~, ext] = fileparts(src);
        if strcmp(ext, '.mat')
            d = load(src);
            if isfield(d, 'data')
                d = d.data;
            end
        else
            d = read_npz(src);
        end
        validate_input(d, bc.(id));
        save(dst, '-struct', 'd');
        meta = struct('type', 'Imported prepared input, validated against latest protocol', 'source', source, ...
            'source_archive_sha256', archive_hash, 'source_member_sha256', filehash(src), 'mat_sha256', filehash(dst));
        write_record(fullfile(out, [id '_provenance.mat']), meta);
        imported{end+1} = id;
        fprintf('%s imported and validated\n', id);
    end
end
