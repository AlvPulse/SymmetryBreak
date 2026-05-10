def greedy_phase_removal(element_unique_phases, element_phase_counts, Q):
    period_phases_selection = []
    for n, unique_phases in enumerate(element_unique_phases):
        if len(unique_phases) > Q:
            counts = element_phase_counts[n]
            # Tie break by phase value for consistent behavior
            sorted_phases = sorted(unique_phases, key=lambda x: (counts.get(x, 0), x), reverse=True)
            period_phases_selection.append(tuple(sorted_phases[:Q]))
        else:
            period_phases_selection.append(tuple(unique_phases))
    return period_phases_selection
