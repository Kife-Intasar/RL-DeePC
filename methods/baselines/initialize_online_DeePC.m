function initialize_online_DeePC(o, P, method, l)
% {'C9','C10'}: method-specific initialization from the common protocol.

c = P.cfg;
o.U = P.onlineU;
o.s = P.onlineS;
o.columns = P.ng;
o.sizes = cellfun(@(x)size(x, 1), P.blocks);
o.w = repelem(c.weights(:), o.sizes(:));
o.threshold = 0;
if strcmp(method, 'C10')
    o.threshold = max(c.c10_gate_floor, c.c10_gate_relative*o.metric(o.s));
end
o.refresh();
end
