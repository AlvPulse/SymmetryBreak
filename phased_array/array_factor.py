import numpy as np

def calculate_array_factor(phases, N, pps):
    n = np.arange(N)
    ideal_phases = n * pps
    diff_phases = np.radians(phases - ideal_phases)
    af_main = np.abs(np.sum(np.exp(1j * diff_phases)))
    gain_drop = 20 * np.log10(af_main / N) if af_main > 0 else -100

    pps_sweep = np.linspace(0, 360, 360)
    af_sweep = np.zeros_like(pps_sweep)
    for i, p_sweep in enumerate(pps_sweep):
        diff_sweep = np.radians(phases - n * p_sweep)
        af_sweep[i] = np.abs(np.sum(np.exp(1j * diff_sweep)))

    beamwidth = 360 / N
    mask = np.abs(pps_sweep - (pps % 360)) > beamwidth
    mask = mask & (np.abs(pps_sweep - (pps % 360) + 360) > beamwidth)
    mask = mask & (np.abs(pps_sweep - (pps % 360) - 360) > beamwidth)

    if np.any(mask):
        sll = 20 * np.log10(np.max(af_sweep[mask]) / N)
    else:
        sll = -100

    return gain_drop, sll
