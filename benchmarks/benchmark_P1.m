function [data, cfg] = benchmark_P1(folder)
    
    [root, ~, bc, ~] = setup_scis();
    if nargin<1
        folder = fullfile(root, 'local_data', 'fair');
    end
    cfg = bc.P1;
    data = load_case(folder, 'P1');
    validate_input(data, cfg);
end
