function [data, cfg] = benchmark_P7(folder)
    
    [root, ~, bc, ~] = setup_scis();
    if nargin<1
        folder = fullfile(root, 'local_data', 'fair');
    end
    cfg = bc.P7;
    data = load_case(folder, 'P7');
    validate_input(data, cfg);
end
