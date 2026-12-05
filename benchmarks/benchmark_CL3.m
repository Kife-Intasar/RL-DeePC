function [data, cfg] = benchmark_CL3(folder)
    
    [root, ~, bc, ~] = setup_scis();
    if nargin<1
        folder = fullfile(root, 'local_data', 'fair');
    end
    cfg = bc.CL3;
    data = load_case(folder, 'CL3');
    validate_input(data, cfg);
end
