function initialize_C4(o, P, method, l)
% C4: method-specific initialization from the common protocol.

c = P.cfg;
o.R = P.full;
o.diagnostics = P.era_diag;
end
