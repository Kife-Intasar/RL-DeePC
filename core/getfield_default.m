function value=getfield_default(s,name,default)
value=default;
if isfield(s,name), value=s.(name); end
end
