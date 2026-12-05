function s = filehash(paths, extra)
    if nargin<2
        extra = '';
    end
    if ischar(paths)||isstring(paths)
        paths = cellstr(paths);
    end
    md = java.security.MessageDigest.getInstance('SHA-256');
    for j = 1:numel(paths)
        f = fopen(paths{j}, 'r');
        assert(f>=0);
        v = fread(f, inf, 'uint8=>uint8');
        fclose(f);
        md.update(typecast(v(:), 'int8'));
    end
    if ~isempty(extra)
        md.update(typecast(uint8(unicode2native(extra, 'UTF-8')), 'int8'));
    end
    s = lower(reshape(dec2hex(typecast(md.digest(), 'uint8'), 2).', 1, []));
end
