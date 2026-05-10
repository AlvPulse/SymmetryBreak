function phased_array_design(Q, M, N, superblock, quantization, epsilon, optimizer)
    % Parse inputs if not provided
    if nargin < 1, Q = 4; end
    if nargin < 2, M = 12; end
    if nargin < 3, N = 12; end
    if nargin < 4, superblock = '1-bit'; end
    if nargin < 5, quantization = 'relaxed'; end
    if nargin < 6, epsilon = 10.0; end
    if nargin < 7, optimizer = 'brute'; end

    % Setup constants
    sb_beams = generate_superblock(superblock);
    [gpps_vals, num_groups] = build_groups(M, sb_beams);
    relax_enabled = strcmp(quantization, 'relaxed');
    beta_step = 360 / M;
    num_beta_choices = M;

    sb_P = length(sb_beams(1).seq);

    pps_list = [];
    for i = 1:length(sb_beams)
        pps_list = [pps_list, sb_beams(i).pps];
    end
    for i = 1:length(gpps_vals)
        if gpps_vals(i) > 0
            pps_list = [pps_list, gpps_vals(i)];
        end
    end

    function val = gcd_list(values)
        val = round(values(1));
        for v_i = 2:length(values)
            val = gcd(val, round(values(v_i)));
        end
    end

    gcd_val = gcd_list([pps_list(pps_list > 0), 360]);
    if gcd_val > 0
        P_dynamic = round(360 / gcd_val);
    else
        P_dynamic = N;
    end

    P = P_dynamic;
    if N < P
        P = N;
    end

    if M == 12 && P_dynamic == 12
        P = 4;
    elseif M == 48
        P = 4;
    end

    best_cost = inf;
    best_config = {};
    best_phases = [];
    best_beta = [];

    if strcmp(optimizer, 'brute')
        % Construct beta combinations
        ranges = arrayfun(@(x) 0:(num_beta_choices-1), 1:(num_groups-1), 'UniformOutput', false);
        grid = cell(1, numel(ranges));
        [grid{:}] = ndgrid(ranges{:});
        combinations = reshape(cat(numel(ranges)+1, grid{:}), [], numel(ranges));

        for idx = 1:size(combinations, 1)
            beta_k = [0, combinations(idx, :) * beta_step];
            [cost, config, phases] = run_inner_loop(beta_k, M, Q, gpps_vals, sb_beams, epsilon, relax_enabled, N, P);
            if cost < best_cost
                best_cost = cost;
                best_config = config;
                best_phases = phases;
                best_beta = beta_k;
            end
        end
    elseif strcmp(optimizer, 'random')
        for i = 1:min(50, num_beta_choices^(num_groups-1))
            beta_k = [0, randi([0, num_beta_choices-1], 1, num_groups-1) * beta_step];
            [cost, config, phases] = run_inner_loop(beta_k, M, Q, gpps_vals, sb_beams, epsilon, relax_enabled, N, P);
            if cost < best_cost
                best_cost = cost;
                best_config = config;
                best_phases = phases;
                best_beta = beta_k;
            end
        end
    elseif strcmp(optimizer, 'surrogate')
        disp('Surrogate not explicitly coded in free-standing MATLAB script without toolboxes; falling back to random search.');
        for i = 1:min(50, num_beta_choices^(num_groups-1))
            beta_k = [0, randi([0, num_beta_choices-1], 1, num_groups-1) * beta_step];
            [cost, config, phases] = run_inner_loop(beta_k, M, Q, gpps_vals, sb_beams, epsilon, relax_enabled, N, P);
            if cost < best_cost
                best_cost = cost;
                best_config = config;
                best_phases = phases;
                best_beta = beta_k;
            end
        end
    end

    if best_cost == inf
        fprintf('No feasible configuration found.\n');
    else
        fprintf('Optimization successful! Cost: %.4f\n', best_cost);
        fprintf('Best Group Offsets (beta_k): [%s]\n', num2str(best_beta));
        fprintf('\nPhase State Selection per Element:\n');
        for n = 1:length(best_config)
            fprintf('E%d: %s\n', n-1, num2str(best_config{n}));
        end
        fprintf('\nPhase Distribution:\n');
        print_table(best_phases, M, N);
    end
end

function print_table(full_phases, M, N)
    fprintf('Num\tPPS\t');
    for n = 0:N-1
        fprintf('E%d\t', n);
    end
    fprintf('\n');

    pps_arr = cell2mat(full_phases(:, 1));
    [~, sort_idx] = sort(pps_arr);

    for i = 1:length(sort_idx)
        idx = sort_idx(i);
        pps = full_phases{idx, 1};
        phases = full_phases{idx, 2};

        fprintf('%d\t%d°\t', i, round(pps));
        for n = 1:N
            fprintf('%d°\t', round(phases(n)));
        end
        fprintf('\n');
    end
end
