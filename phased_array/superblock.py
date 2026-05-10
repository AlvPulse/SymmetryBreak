import numpy as np

def generate_superblock(sb_type):
    if sb_type == '1-bit':
        return [
            (0,   [0, 0, 0, 0]),
            (90,  [0, 90, 180, 270]),
            (180, [180, 0, 180, 0]),
            (270, [180, 90, 0, 270])
        ]
    elif sb_type == '2-bit':
        # The user's paper outlines the 2-bit uniform phased array construction
        # which achieves M=12 beams using 4 distinct states per element over a 12-element period.
        # But wait, earlier the 2-bit array was *constructed* via the 1-bit block composition.
        # Does the user want the 2-bit "superblock" primitive?
        # The prompt says: "I need you to have 2-bit superblock too... the 12 element 12 phase table 2-bit: Table A.1"
        # Table A.1 defines 12 beams natively!
        return [
            (0,   [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0]),
            (90,  [0, 90, 180, 270, 0, 90, 180, 270, 0, 90, 180, 270]),
            (180, [180, 0, 180, 0, 180, 0, 180, 0, 180, 0, 180, 0]),
            (270, [180, 90, 0, 270, 180, 90, 0, 270, 180, 90, 0, 270]),
            (30,  [60, 90, 120, 150, 180, 210, 240, 270, 300, 330, 0, 30]),
            (120, [240, 0, 120, 240, 0, 120, 240, 0, 120, 240, 0, 120]),
            (210, [240, 90, 300, 150, 0, 210, 60, 270, 120, 330, 180, 30]),
            (300, [60, 0, 300, 240, 180, 120, 60, 0, 300, 240, 180, 120]),
            (60,  [60, 120, 180, 240, 300, 0, 60, 120, 180, 240, 300, 0]),
            (150, [60, 210, 0, 150, 300, 90, 240, 30, 180, 330, 120, 270]),
            (240, [240, 120, 0, 240, 120, 0, 240, 120, 0, 240, 120, 0]),
            (330, [240, 210, 180, 150, 120, 90, 60, 30, 0, 330, 300, 270])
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
