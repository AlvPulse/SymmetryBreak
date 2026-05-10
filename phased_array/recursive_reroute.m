function [success, seq] = recursive_reroute(combos, target_pps, period_phases_selection, P, relax_enabled, epsilon)
    success = false;
    seq = [];

    for c_idx = 1:size(combos, 1)
        p0 = combos(c_idx, 1);
        pps = combos(c_idx, 3);
        tol = 1e-5;
        if relax_enabled, tol = epsilon; end
        if check_relaxed_equality(pps, target_pps, tol)
            seq_temp = [p0];
            possible = true;
            for n = 1:P-1
                pn = mod(p0 + n * pps, 360);
                found_match = false;
                for avail_p = period_phases_selection{n+1}
                    if check_relaxed_equality(pn, avail_p, tol)
                        seq_temp = [seq_temp, avail_p];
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
                seq = seq_temp;
                success = true;
                return;
            end
        end
    end
end
