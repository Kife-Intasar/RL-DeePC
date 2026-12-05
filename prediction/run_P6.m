function rows = run_P6(methods, varargin)
% Run the complete P6 experiment with the selected methods.
% Default: all nine primary methods and the full configured horizon.
if nargin < 1 || isempty(methods)
    methods = 'all';
end
rows = run_fair({'P6'}, methods, varargin{:});
end
