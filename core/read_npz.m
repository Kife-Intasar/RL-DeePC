function d = read_npz(path)
    % Numeric, non-object numeric array .npz reader. Handles NPY 1/2/3 headers and C/F order.
    tmp = tempname;
    mkdir(tmp);
    cl = onCleanup(@()rmdir(tmp, 's'));
    unzip(path, tmp);
    ff = dir(fullfile(tmp, '*.npy'));
    assert(~isempty(ff), 'No NPY arrays in archive');
    d = struct();
    for i = 1:numel(ff)
        [~, name] = fileparts(ff(i).name);
        assert(isvarname(name), 'Invalid array field name');
        d.(name) = read_npy(fullfile(tmp, ff(i).name));
    end
end

function x = read_npy(path)
    f = fopen(path, 'r', 'ieee-le');
    assert(f>=0);
    cl = onCleanup(@()fclose(f));
    magic = fread(f, 6, 'uint8=>uint8').';
    assert(isequal(magic, uint8([147 78 85 77 80 89])), 'Invalid NPY');
    ver = fread(f, 2, 'uint8');
    if ver(1)==1
        n = fread(f, 1, 'uint16');
    else
        n = fread(f, 1, 'uint32');
    end
    h = char(fread(f, n, 'uint8').');
    typ = regexp(h, "'descr'\s*:\s*'([^']+)'", 'tokens', 'once');
    shape = regexp(h, "'shape'\s*:\s*\(([^)]*)\)", 'tokens', 'once');
    fort = regexp(h, "'fortran_order'\s*:\s*(True|False)", 'tokens', 'once');
    assert(~isempty(typ)&&~isempty(shape)&&~isempty(fort), 'Invalid NPY header');
    t = typ{1};
    dims = sscanf(strrep(shape{1}, ',', ' '), '%d').';
    order = 'ieee-le';
    if t(1)=='>'
        order = 'ieee-be';
    end
    switch t(2:end)
        case 'f8'
            pr = 'double';
        case 'f4'
            pr = 'single';
        case 'i8'
            pr = 'int64';
        case 'i4'
            pr = 'int32';
        case 'i2'
            pr = 'int16';
        case 'i1'
            pr = 'int8';
        case 'u8'
            pr = 'uint64';
        case 'u4'
            pr = 'uint32';
        case 'u2'
            pr = 'uint16';
        case 'u1'
            pr = 'uint8';
        case 'b1'
            pr = 'uint8';
        otherwise
            error('Unsupported NPY dtype %s', t);
    end
    x = fread(f, prod(dims), [pr '=>double'], 0, order);
    assert(numel(x)==prod(dims), 'Truncated NPY');
    if isempty(dims)||numel(dims)==1
        return;
    end
    if strcmp(fort{1}, 'True')
        x = reshape(x, dims);
    else
        x = permute(reshape(x, fliplr(dims)), numel(dims):-1:1);
    end
end
