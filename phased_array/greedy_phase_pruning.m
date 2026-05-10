function period_phases_selection = greedy_phase_pruning(element_unique_phases, element_phase_counts, Q, P)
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
end
