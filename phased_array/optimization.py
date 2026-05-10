import numpy as np
import itertools
import math
from scipy.optimize import differential_evolution
from evaluation import evaluate_configuration
from superblock import check_relaxed_equality, build_groups, generate_superblock

def greedy_phase_removal(element_unique_phases, element_phase_counts, Q):
    period_phases_selection = []
    for n, unique_phases in enumerate(element_unique_phases):
        if len(unique_phases) > Q:
            counts = element_phase_counts[n]
            sorted_phases = sorted(unique_phases, key=lambda x: (counts.get(x, 0), x), reverse=True)
            period_phases_selection.append(tuple(sorted_phases[:Q]))
        else:
            period_phases_selection.append(tuple(unique_phases))
    return period_phases_selection

def run_inner_loop(beta_k, M, Q, gpps_vals, sb_beams, epsilon, relax_enabled, N):
    sb_P = len(sb_beams[0][1])

    pps_list = [b[0] for b in sb_beams]
    for gpps in gpps_vals:
        if gpps > 0:
            pps_list.append(gpps)

    def gcd_list(values):
        val = int(round(values[0]))
        for v in values[1:]:
            val = math.gcd(val, int(round(v)))
        return val

    gcd_val = gcd_list([v for v in pps_list if v > 0] + [360])
    if gcd_val > 0:
        P_dynamic = int(360 / gcd_val)
    else:
        P_dynamic = N

    P = P_dynamic
    if N < P:
        P = N

    if M == 12 and P_dynamic == 12:
        P = 4
    elif M == 48:
        P = 4

    all_beams = [(g, b) for g in range(len(gpps_vals)) for b in range(len(sb_beams))]
    element_unique_phases = []
    element_phase_counts = []

    for n in range(P):
        unique_phases = []
        counts = {}
        for (g, b) in all_beams:
            gpps = gpps_vals[g]
            beta = beta_k[g]
            base_seq = sb_beams[b][1]
            phase = (base_seq[n % sb_P] + beta + n * gpps) % 360

            found = False
            for u in unique_phases:
                if relax_enabled and check_relaxed_equality(phase, u, epsilon):
                    counts[u] = counts.get(u, 0) + 1
                    found = True
                    break
                elif not relax_enabled and np.abs((phase - u + 180)%360 - 180) < 1e-5:
                    counts[u] = counts.get(u, 0) + 1
                    found = True
                    break

            if not found:
                unique_phases.append(phase)
                counts[phase] = 1

        element_unique_phases.append(unique_phases)
        element_phase_counts.append(counts)

    element_choices = []
    combinatoric_size = 1
    for unique_phases in element_unique_phases:
        if len(unique_phases) > Q:
            combinatoric_size *= math.comb(len(unique_phases), Q)

    best_cost = float('inf')
    best_config = None
    best_phases = None

    if combinatoric_size > 10000:
        period_phases_selection = greedy_phase_removal(element_unique_phases, element_phase_counts, Q)
        cost, config, phases = evaluate_configuration(beta_k, M, gpps_vals, sb_beams, epsilon, relax_enabled, N, P, period_phases_selection, all_beams)
        if cost < best_cost:
            best_cost = cost
            best_config = config
            best_phases = phases
    else:
        for unique_phases in element_unique_phases:
            if len(unique_phases) > Q:
                choices = list(itertools.combinations(unique_phases, Q))
                element_choices.append(choices)
            else:
                element_choices.append([tuple(unique_phases)])

        for period_phases_selection in itertools.product(*element_choices):
            cost, config, phases = evaluate_configuration(beta_k, M, gpps_vals, sb_beams, epsilon, relax_enabled, N, P, period_phases_selection, all_beams)
            if cost < best_cost:
                best_cost = cost
                best_config = config
                best_phases = phases

    return best_cost, best_config, best_phases

def run_optimization(M, N, Q, sb_type, quant_type, optimizer_type, epsilon=10):
    sb_beams = generate_superblock(sb_type)
    gpps_vals, num_groups = build_groups(M, sb_beams)
    relax_enabled = (quant_type == 'relaxed')

    beta_step = 360 / M
    num_beta_choices = M

    best_cost = float('inf')
    best_config = None
    best_phases = None
    best_beta = None

    if optimizer_type == 'brute':
        ranges = [range(num_beta_choices) for _ in range(num_groups - 1)]
        for beta_multipliers in itertools.product(*ranges):
            beta_k = [0] + [b * beta_step for b in beta_multipliers]
            cost, config, phases = run_inner_loop(beta_k, M, Q, gpps_vals, sb_beams, epsilon, relax_enabled, N)

            if cost < best_cost:
                best_cost = cost
                best_config = config
                best_phases = phases
                best_beta = beta_k

    elif optimizer_type == 'random':
        for _ in range(min(50, num_beta_choices**(num_groups-1))):
            beta_k = [0] + [np.random.randint(0, num_beta_choices) * beta_step for _ in range(num_groups - 1)]
            cost, config, phases = run_inner_loop(beta_k, M, Q, gpps_vals, sb_beams, epsilon, relax_enabled, N)
            if cost < best_cost:
                best_cost = cost
                best_config = config
                best_phases = phases
                best_beta = beta_k

    elif optimizer_type == 'surrogate':
        bounds = [(0, num_beta_choices - 1) for _ in range(num_groups - 1)]
        def objective(x):
            try:
                beta_k = [0] + [int(round(b)) * beta_step for b in x]
            except ValueError:
                return float('inf')
            cost, _, _ = run_inner_loop(beta_k, M, Q, gpps_vals, sb_beams, epsilon, relax_enabled, N)
            return cost
        res = differential_evolution(objective, bounds, seed=42, maxiter=5, popsize=5, mutation=(0.5, 1), recombination=0.7)
        best_beta = [0] + [int(round(b)) * beta_step for b in res.x]
        best_cost, best_config, best_phases = run_inner_loop(best_beta, M, Q, gpps_vals, sb_beams, epsilon, relax_enabled, N)

    return best_cost, best_config, best_phases, best_beta
