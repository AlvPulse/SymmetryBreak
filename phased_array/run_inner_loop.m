function [cost, best_config, best_phases] = run_inner_loop(beta_k, M, Q, gpps_vals, sb_beams, epsilon, relax_enabled, N, P)
    sb_P = length(sb_beams(1).seq);
    all_beams = [];
    for g = 1:length(gpps_vals)
        for b = 1:length(sb_beams)
            all_beams = [all_beams; g, b];
        end
    end

    element_unique_phases = cell(1, P);
    element_phase_counts = cell(1, P);

    for n = 0:P-1
        unique_phases = [];
        counts = [];
        for i = 1:size(all_beams, 1)
            g = all_beams(i, 1);
            b = all_beams(i, 2);
            gpps = gpps_vals(g);
            beta = beta_k(g);
            base_seq = sb_beams(b).seq;
            phase = mod(base_seq(mod(n, sb_P) + 1) + beta + n * gpps, 360);

            found = false;
            for u_idx = 1:length(unique_phases)
                u = unique_phases(u_idx);
                if relax_enabled && check_relaxed_equality(phase, u, epsilon)
                    counts(u_idx) = counts(u_idx) + 1;
                    found = true;
                    break;
                elseif ~relax_enabled && abs(mod(phase - u + 180, 360) - 180) < 1e-5
                    counts(u_idx) = counts(u_idx) + 1;
                    found = true;
                    break;
                end
            end

            if ~found
                unique_phases = [unique_phases, phase];
                counts = [counts, 1];
            end
        end
        element_unique_phases{n+1} = unique_phases;
        element_phase_counts{n+1} = counts;
    end

    combinatoric_size = 1;
    for i = 1:length(element_unique_phases)
        if length(element_unique_phases{i}) > Q
            combinatoric_size = combinatoric_size * nchoosek(length(element_unique_phases{i}), Q);
        end
    end

    best_cost = inf;
    best_config = {};
    best_phases = [];

    if combinatoric_size > 10000
        period_phases_selection = cell(1, P);
        for n = 1:P
            unique_phases = element_unique_phases{n};
            if length(unique_phases) > Q
                counts = element_phase_counts{n};
                [~, sort_idx] = sort(counts, 'descend');
                sorted_phases = unique_phases(sort_idx);
                period_phases_selection{n} = sorted_phases(1:Q);
            else
                period_phases_selection{n} = unique_phases;
            end
        end

        [cost, config, phases] = evaluate_configuration(beta_k, M, gpps_vals, sb_beams, epsilon, relax_enabled, N, P, period_phases_selection, all_beams);
        if cost < best_cost
            best_cost = cost;
            best_config = config;
            best_phases = phases;
        end
    else
        element_choices = cell(1, P);
        for i = 1:P
            if length(element_unique_phases{i}) > Q
                element_choices{i} = nchoosek(element_unique_phases{i}, Q);
            else
                element_choices{i} = element_unique_phases{i};
            end
        end

        grid = cell(1, P);
        idx_ranges = arrayfun(@(x) 1:size(element_choices{x}, 1), 1:P, 'UniformOutput', false);
        [grid{:}] = ndgrid(idx_ranges{:});
        idx_combinations = reshape(cat(P+1, grid{:}), [], P);

        for idx = 1:size(idx_combinations, 1)
            period_phases_selection = cell(1, P);
            for n = 1:P
                period_phases_selection{n} = element_choices{n}(idx_combinations(idx, n), :);
            end

            [cost, config, phases] = evaluate_configuration(beta_k, M, gpps_vals, sb_beams, epsilon, relax_enabled, N, P, period_phases_selection, all_beams);
            if cost < best_cost
                best_cost = cost;
                best_config = config;
                best_phases = phases;
            end
        end
    end
end
