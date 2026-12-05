function [data, cfg] = benchmark_CL1(folder)
    
    [root, ~, bc, ~] = setup_scis();
    if nargin<1
        folder = fullfile(root, 'local_data', 'fair');
    end
    cfg = bc.CL1;
    data = load_case(folder, 'CL1');
    validate_input(data, cfg);
end
