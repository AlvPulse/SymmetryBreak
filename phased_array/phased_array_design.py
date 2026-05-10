import argparse
from optimization import run_optimization

def print_table(full_phases, M, N):
    print(f"Num\tPPS\t" + "\t".join([f"E {n}" for n in range(N)]))
    beam_idx = 1
    beams = []
    for (g, b), phases in full_phases.items():
        p0 = phases[0]
        p1 = phases[1]
        pps = (p1 - p0) % 360
        beams.append((pps, phases))

    beams.sort(key=lambda x: x[0])

    for pps, phases in beams:
        phase_strs = "\t".join([f"{int(p)}°" for p in phases])
        print(f"{beam_idx}\t{int(pps)}°\t{phase_strs}")
        beam_idx += 1

if __name__ == '__main__':
    parser = argparse.ArgumentParser(description="Phased Array Design Algorithm")
    parser.add_argument('-Q', type=int, required=True, help="Quantization resolution (e.g., 4 for 2-bit)")
    parser.add_argument('-M', type=int, required=True, help="Number of beams")
    parser.add_argument('-N', type=int, required=True, help="Number of elements")
    parser.add_argument('--superblock', type=str, choices=['1-bit', '2-bit'], default='1-bit')
    parser.add_argument('--quantization', type=str, choices=['fixed', 'relaxed'], default='relaxed')
    parser.add_argument('--epsilon', type=float, default=10.0)
    parser.add_argument('--optimizer', type=str, choices=['brute', 'random', 'surrogate'], default='brute')

    args = parser.parse_args()

    cost, config, phases, best_beta = run_optimization(args.M, args.N, args.Q, args.superblock, args.quantization, args.optimizer, args.epsilon)

    if cost == float('inf'):
        print("No feasible configuration found.")
    else:
        print(f"Optimization successful! Cost: {cost:.4f}")
        print(f"Best Group Offsets (beta_k): {best_beta}")

        print("\nPhase State Selection per Element:")
        for n, states in enumerate(config):
            state_str = ",".join([str(int(s)) for s in states])
            print(f"E{n}: {state_str}")

        print("\nPhase Distribution:")
        print_table(phases, args.M, args.N)
