function [data, cfg] = benchmark_P2(folder)
    
    [root, ~, bc, ~] = setup_scis();
    if nargin<1
        folder = fullfile(root, 'local_data', 'fair');
    end
    cfg = bc.P2;
    data = load_case(folder, 'P2');
    validate_input(data, cfg);
end
