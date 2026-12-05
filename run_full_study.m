function report = run_full_study(varargin)


[root, ~, ~, ~] = setup_scis();
p = inputParser;
addParameter(p, 'PreparedInputs', '');
addParameter(p, 'NanoSource', '');
addParameter(p, 'DownloadNano', false);
addParameter(p, 'SkipMatched', false);
addParameter(p, 'Resume', true);
addParameter(p, 'OutputDir', fullfile(root, 'raw_results', 'full_study'));
parse(p, varargin{:});
op = p.Results;
folder = fullfile(root, 'local_data', 'fair');
if ~isfile(fullfile(folder, 'CL1.mat'))
    if ~isempty(op.PreparedInputs)
        import_fair_inputs(op.PreparedInputs);
    elseif ~isempty(op.NanoSource)
        prepare_nano_data(op.NanoSource);
    elseif op.DownloadNano
        prepare_nano_data();
    end
end
assert(check_fair_inputs(folder), ...
    'Full study requires all 12 benchmark inputs. Supply the original CL1 dataset.');
report = test_scis('RequireAllInputs', true);
report.paper_equations = test_paper_equations();
if ~report.passed
    warning('Local parity or stationarity diagnostic is unqualified; see report. Each run retains independent qualification flags.');
end
run_all_primary('DataDir', folder, 'OutputDir', op.OutputDir, ...
    'SkipMatched', op.SkipMatched, 'Resume', op.Resume);
report.results_directory = op.OutputDir;
end
