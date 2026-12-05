function rows = run_P5(methods, varargin)
% Run the complete P5 experiment with the selected methods.
% Default: all nine primary methods and the full configured horizon.
if nargin < 1 || isempty(methods)
    methods = 'all';
end
rows = run_fair({'P5'}, methods, varargin{:});
end
