import numpy as np

def generate_superblock(sb_type):
    if sb_type == '1-bit':
        return [
            (0,   [0, 0, 0, 0]),
            (90,  [0, 90, 180, 270]),
            (180, [180, 0, 180, 0]),
            (270, [180, 90, 0, 270])
        ]
    else:
        raise ValueError("Unsupported superblock type.")

def build_groups(M, sb_beams):
    num_beams_per_sb = len(sb_beams)
    num_groups = int(np.ceil(M / num_beams_per_sb))
    gpps_vals = np.arange(num_groups) * (360 / M)
    return gpps_vals, num_groups

def check_relaxed_equality(p1, p2, epsilon):
    diff = np.abs((p1 - p2 + 180) % 360 - 180)
    return diff <= epsilon
