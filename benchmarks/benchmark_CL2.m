function [data, cfg] = benchmark_CL2(folder)

    [root, ~, bc, ~] = setup_scis();
    if nargin<1
        folder = fullfile(root, 'local_data', 'fair');
    end
    cfg = bc.CL2;
    data = load_case(folder, 'CL2');
    validate_input(data, cfg);
end
