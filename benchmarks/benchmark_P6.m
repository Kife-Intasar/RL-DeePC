function [data, cfg] = benchmark_P6(folder)
    
    [root, ~, bc, ~] = setup_scis();
    if nargin<1
        folder = fullfile(root, 'local_data', 'fair');
    end
    cfg = bc.P6;
    data = load_case(folder, 'P6');
    validate_input(data, cfg);
end
