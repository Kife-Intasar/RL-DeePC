function [data, cfg] = benchmark_CL4(folder)
    
    [root, ~, bc, ~] = setup_scis();
    if nargin<1
        folder = fullfile(root, 'local_data', 'fair');
    end
    cfg = bc.CL4;
    data = load_case(folder, 'CL4');
    validate_input(data, cfg);
end
