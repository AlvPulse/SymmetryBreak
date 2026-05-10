from superblock import check_relaxed_equality

def recursive_reroute(combos, target_pps, period_phases_selection, P, relax_enabled, epsilon):
    """
    Checks if a recursive rerouting match exists for the targeted PPS across all combinations.
    """
    for (p0, p1, pps) in combos:
        if check_relaxed_equality(pps, target_pps, epsilon if relax_enabled else 1e-5):
            seq = [p0]
            possible = True
            for n in range(1, P):
                pn = (p0 + n * pps) % 360
                found_match = False
                for avail_p in period_phases_selection[n % len(period_phases_selection)]:
                    if check_relaxed_equality(pn, avail_p, epsilon if relax_enabled else 1e-5):
                        seq.append(avail_p)
                        found_match = True
                        break
                if not found_match:
                    possible = False
                    break

            if possible:
                return True, seq

    return False, None
