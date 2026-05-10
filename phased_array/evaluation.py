import numpy as np
from array_factor import calculate_array_factor
from superblock import check_relaxed_equality

def evaluate_configuration(beta_k, M, gpps_vals, sb_beams, epsilon, relax_enabled, N, P, period_phases_selection, all_beams):
    beam_assignments = {}
    dropped_beams = {}
    sb_P = len(sb_beams[0][1])

    for (g, b) in all_beams:
        gpps = gpps_vals[g]
        beta = beta_k[g]
        base_seq = sb_beams[b][1]

        valid_seq = []
        is_dropped = False
        for n in range(P):
            ideal_phase = (base_seq[n % sb_P] + beta + n * gpps) % 360
            found = False
            for p in period_phases_selection[n]:
                if check_relaxed_equality(ideal_phase, p, epsilon if relax_enabled else 1e-5):
                    valid_seq.append(p)
                    found = True
                    break
            if not found:
                is_dropped = True
                dropped_beams[(g, b)] = n
                break

        if not is_dropped:
            beam_assignments[(g, b)] = valid_seq

    if dropped_beams:
        combos = []
        for p0 in period_phases_selection[0]:
            for p1 in period_phases_selection[1]:
                pps = (p1 - p0) % 360
                combos.append((p0, p1, pps))

        for (g, b), drop_n in dropped_beams.items():
            target_pps = (sb_beams[b][0] + gpps_vals[g]) % 360
            reroute_success = False

            for (p0, p1, pps) in combos:
                if check_relaxed_equality(pps, target_pps, epsilon if relax_enabled else 1e-5):
                    seq = [p0]
                    possible = True
                    for n in range(1, P):
                        pn = (p0 + n * pps) % 360
                        found_match = False
                        for avail_p in period_phases_selection[n]:
                            if check_relaxed_equality(pn, avail_p, epsilon if relax_enabled else 1e-5):
                                seq.append(avail_p)
                                found_match = True
                                break
                        if not found_match:
                            possible = False
                            break

                    if possible:
                        beam_assignments[(g, b)] = seq
                        reroute_success = True
                        break

            if not reroute_success:
                return float('inf'), None, None

    total_gain_drop = 0
    relaxed_uses = 0
    full_phases = {b_tuple: [] for b_tuple in all_beams}

    for (g, b) in all_beams:
        seq = beam_assignments[(g, b)]
        pps = (sb_beams[b][0] + gpps_vals[g]) % 360

        extended_seq = []
        for n in range(N):
            assigned_p = seq[n % len(seq)]
            extended_seq.append(assigned_p)

            beta = beta_k[g]
            ideal_p = (sb_beams[b][1][n % sb_P] + beta + n * gpps_vals[g]) % 360
            if np.abs((assigned_p - ideal_p + 180)%360 - 180) > 1e-5:
                relaxed_uses += 1

        full_phases[(g, b)] = extended_seq

        gd, sll = calculate_array_factor(np.array(extended_seq), N, pps)
        total_gain_drop += np.abs(gd)

    cost = total_gain_drop / len(all_beams) + relaxed_uses * 0.1
    return cost, period_phases_selection, full_phases
