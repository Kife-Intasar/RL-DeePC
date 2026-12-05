function T = collect_fair(folder)
    root = fileparts(mfilename('fullpath'));
    addpath(fullfile(root, 'core'));
    if nargin<1
        folder = fullfile(fileparts(mfilename('fullpath')), 'raw_results', 'fair');
    end
    ff = dir(fullfile(folder, '*', '*', 'summary.mat'));
    fields = {'case', 'method', 'status', 'lambda_value', 'log10_lambda', 'validation_loss', 'validation_candidates', 'boundary_selected', 'loss_mean', 'loss_sd', 'stationarity_verified', 'geometry_verified', 'eligible_primary', 'first_rmse', 'tracking_rmse_mean', 'tracking_rmse_sd', 'accepted_steps', 'output_exceedance_steps', 'mean_qp_dimension', 'mean_coefficient_dimension', 'mean_ms', 'p95_ms', 'max_ms', 'paper_log10_lambda','regularizer_matches_paper','actual_ng','reported_ng','dictionary_columns_match', ...
        'actual_hybrid_dimension','reported_hybrid_dimension','hybrid_dimension_matches', ...
        'input_exceedance_steps','slew_exceedance_steps','max_input_violation','max_slew_violation','max_output_violation','fallback_count','certified_count','all_queries_certified','fallback_s','certificate_s','error', 'input_sha256', 'config_sha256'};
    v = cell(numel(ff), numel(fields));
    sig = {};
    ih = struct();
    for i = 1:numel(ff)
        r = read_record(fullfile(ff(i).folder, ff(i).name));
        for j = 1:numel(fields)
            if isfield(r, fields{j})
                z = r.(fields{j});
                if ~isempty(z)
                    v{i, j} = z;
                end
            end
        end
        if ~isempty(r.input_sha256)
            if isfield(ih, r.case)
                assert(strcmp(ih.(r.case), r.input_sha256), 'Mixed case input hashes');
            end
            ih.(r.case) = r.input_sha256;
            sig{end+1} = r.config_sha256;
        end
    end
    assert(numel(unique(sig))<=1, 'Mixed protocol/code hashes; use clean output directory');
    T = cell2table(v, 'VariableNames', fields);
    writetable(T, fullfile(folder, 'collected_summary.csv'));
end
