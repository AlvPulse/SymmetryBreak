function [cost, period_phases_selection, full_phases] = evaluate_configuration(beta_k, M, gpps_vals, sb_beams, epsilon, relax_enabled, N, P, period_phases_selection, all_beams)
    beam_assignments = containers.Map('KeyType', 'char', 'ValueType', 'any');
    dropped_beams = containers.Map('KeyType', 'char', 'ValueType', 'any');
    sb_P = length(sb_beams(1).seq);

    for i = 1:size(all_beams, 1)
        g = all_beams(i, 1);
        b = all_beams(i, 2);
        key = sprintf('%d_%d', g, b);

        gpps = gpps_vals(g);
        beta = beta_k(g);
        base_seq = sb_beams(b).seq;

        valid_seq = [];
        is_dropped = false;
        for n = 0:P-1
            ideal_phase = mod(base_seq(mod(n, sb_P) + 1) + beta + n * gpps, 360);
            found = false;
            for p = period_phases_selection{n+1}
                tol = 1e-5;
                if relax_enabled, tol = epsilon; end
                if check_relaxed_equality(ideal_phase, p, tol)
                    valid_seq = [valid_seq, p];
                    found = true;
                    break;
                end
            end
            if ~found
                is_dropped = true;
                dropped_beams(key) = n;
                break;
            end
        end
        if ~is_dropped
            beam_assignments(key) = valid_seq;
        end
    end

    if dropped_beams.Count > 0
        combos = [];
        p0_opts = period_phases_selection{1};
        p1_opts = period_phases_selection{2};
        for p0 = p0_opts
            for p1 = p1_opts
                pps = mod(p1 - p0, 360);
                combos = [combos; p0, p1, pps];
            end
        end

        drop_keys = dropped_beams.keys;
        for k = 1:length(drop_keys)
            key = drop_keys{k};
            parts = sscanf(key, '%d_%d');
            g = parts(1); b = parts(2);

            target_pps = mod(sb_beams(b).pps + gpps_vals(g), 360);
            reroute_success = false;

            for c_idx = 1:size(combos, 1)
                p0 = combos(c_idx, 1);
                pps = combos(c_idx, 3);
                tol = 1e-5;
                if relax_enabled, tol = epsilon; end
                if check_relaxed_equality(pps, target_pps, tol)
                    seq = [p0];
                    possible = true;
                    for n = 1:P-1
                        pn = mod(p0 + n * pps, 360);
                        found_match = false;
                        for avail_p = period_phases_selection{n+1}
                            if check_relaxed_equality(pn, avail_p, tol)
                                seq = [seq, avail_p];
                                found_match = true;
                                break;
                            end
                        end
                        if ~found_match
                            possible = false;
                            break;
                        end
                    end
                    if possible
                        beam_assignments(key) = seq;
                        reroute_success = true;
                        break;
                    end
                end
            end

            if ~reroute_success
                cost = inf;
                period_phases_selection = {};
                full_phases = [];
                return;
            end
        end
    end

    total_gain_drop = 0;
    relaxed_uses = 0;
    full_phases = cell(size(all_beams, 1), 2);

    for i = 1:size(all_beams, 1)
        g = all_beams(i, 1);
        b = all_beams(i, 2);
        key = sprintf('%d_%d', g, b);

        seq = beam_assignments(key);
        pps = mod(sb_beams(b).pps + gpps_vals(g), 360);

        extended_seq = zeros(1, N);
        for n = 0:N-1
            assigned_p = seq(mod(n, P) + 1);
            extended_seq(n+1) = assigned_p;

            beta = beta_k(g);
            ideal_p = mod(sb_beams(b).seq(mod(n, sb_P) + 1) + beta + n * gpps_vals(g), 360);
            if abs(mod(assigned_p - ideal_p + 180, 360) - 180) > 1e-5
                relaxed_uses = relaxed_uses + 1;
            end
        end

        full_phases{i, 1} = pps;
        full_phases{i, 2} = extended_seq;

        [gd, sll] = calculate_array_factor(extended_seq, N, pps);
        total_gain_drop = total_gain_drop + abs(gd);
    end

    cost = total_gain_drop / size(all_beams, 1) + relaxed_uses * 0.1;
end
