function [d, path] = load_case(folder, caseid)
    path = fullfile(folder, [caseid '.mat']);
    assert(isfile(path), 'Missing benchmark %s. For CL1 use prepare_nano_data or import_fair_inputs.', path);
    d = load(path);
    if isfield(d, 'data')
        d = d.data;
    end
    if startsWith(caseid, 'CL')&&~isfield(d, 'noise_seeds')
        root = fileparts(fileparts(mfilename('fullpath')));
        bank = load(fullfile(root, 'benchmarks', 'noise_bank.mat'), 'noise_seeds', caseid);
        T = size(d.reference, 1);
        n = size(d.A, 1);
        p = size(d.C, 1);
        stream = bank.(caseid);
        assert(T*(n+p)<=size(stream, 1), 'Noise bank capacity exceeded');
        d.noise_seeds = bank.noise_seeds;
        d.process_noise_standard = zeros(T, n, numel(bank.noise_seeds));
        d.measurement_noise_standard = zeros(T, p, numel(bank.noise_seeds));
        for k = 1:numel(bank.noise_seeds)
            d.process_noise_standard(:, :, k) = FairMath.unvec(stream(1:T*n, k), n);
            d.measurement_noise_standard(:, :, k) = FairMath.unvec(stream(T*n+1:T*(n+p), k), p);
        end
    end
end
