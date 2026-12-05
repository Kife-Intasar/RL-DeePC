function [data, cfg] = benchmark_CL5(folder)
    
    [root, ~, bc, ~] = setup_scis();
    if nargin<1
        folder = fullfile(root, 'local_data', 'fair');
    end
    cfg = bc.CL5;
    data = load_case(folder, 'CL5');
    validate_input(data, cfg);
end
