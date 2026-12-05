function rows = run_CL1(methods, varargin)
% Run the complete CL1 experiment with the selected methods.
% Default: all nine primary methods and the full configured horizon.
if nargin < 1 || isempty(methods)
    methods = 'all';
end
rows = run_fair({'CL1'}, methods, varargin{:});
end
