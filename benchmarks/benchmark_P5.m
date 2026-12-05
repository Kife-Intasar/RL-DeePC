function [data, cfg] = benchmark_P5(folder)
    
    [root, ~, bc, ~] = setup_scis();
    if nargin<1
        folder = fullfile(root, 'local_data', 'fair');
    end
    cfg = bc.P5;
    data = load_case(folder, 'P5');
    validate_input(data, cfg);
end
