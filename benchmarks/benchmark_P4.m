function [data, cfg] = benchmark_P4(folder)
  
    [root, ~, bc, ~] = setup_scis();
    if nargin<1
        folder = fullfile(root, 'local_data', 'fair');
    end
    cfg = bc.P4;
    data = load_case(folder, 'P4');
    validate_input(data, cfg);
end
