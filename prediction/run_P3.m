function rows = run_P3(methods, varargin)
% Run the complete P3 experiment with the selected methods.
% Default: all nine primary methods and the full configured horizon.
if nargin < 1 || isempty(methods)
    methods = 'all';
end
rows = run_fair({'P3'}, methods, varargin{:});
end
