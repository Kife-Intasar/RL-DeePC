function tr = segments(d, prefix)
    u = d.([prefix '_u']);
    y = d.([prefix '_y']);
    key = [prefix '_segment_lengths'];
    if isfield(d, key)
        cuts = d.(key);
    else
        cuts = size(u, 1);
    end
    cuts = cuts(:);
    assert(sum(cuts)==size(u, 1)&&size(u, 1)==size(y, 1)&&all(cuts>0)&&all(cuts==floor(cuts)), 'Invalid segment lengths');
    tr = [mat2cell(u, cuts, size(u, 2)), mat2cell(y, cuts, size(y, 2))];
end
