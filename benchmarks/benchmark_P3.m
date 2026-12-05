function [data, cfg] = benchmark_P3(folder)
    
    [root, ~, bc, ~] = setup_scis();
    if nargin<1
        folder = fullfile(root, 'local_data', 'fair');
    end
    cfg = bc.P3;
    data = load_case(folder, 'P3');
    validate_input(data, cfg);
end
