function payload = read_record(path)
    s = load(path, 'payload');
    assert(isfield(s, 'payload'), 'Invalid MAT record: %s', path);
    payload = s.payload;
end
