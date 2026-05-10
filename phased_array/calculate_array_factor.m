function [gd, sll] = calculate_array_factor(phases, N, pps)
    n = 0:N-1;
    ideal_phases = n * pps;
    diff_phases = deg2rad(phases - ideal_phases);
    af_main = abs(sum(exp(1j * diff_phases)));
    if af_main > 0
        gd = 20 * log10(af_main / N);
    else
        gd = -100;
    end

    pps_sweep = linspace(0, 360, 360);
    af_sweep = zeros(size(pps_sweep));
    for i = 1:length(pps_sweep)
        p_sweep = pps_sweep(i);
        diff_sweep = deg2rad(phases - n * p_sweep);
        af_sweep(i) = abs(sum(exp(1j * diff_sweep)));
    end

    beamwidth = 360 / N;
    mask = abs(pps_sweep - mod(pps, 360)) > beamwidth & ...
           abs(pps_sweep - mod(pps, 360) + 360) > beamwidth & ...
           abs(pps_sweep - mod(pps, 360) - 360) > beamwidth;

    if any(mask)
        sll = 20 * log10(max(af_sweep(mask)) / N);
    else
        sll = -100;
    end
end
