import cupy as cp
import numpy as np

# ============================================================
# CONFIG
# ============================================================

N = 120                  # protein length
BATCH = 512              # number of chains
STEPS = 300              # early irreversible steps
DT = 5e-4
SELF_AVOID_R = 0.6
MAX_ATTEMPTS = 50        # per bead, for SAW construction

cp.random.seed(0)

# ============================================================
# TRUE SELF-AVOIDING RANDOM CHAIN (SAW)
# ============================================================

def random_self_avoiding_chain(N, r=SELF_AVOID_R):
    x = cp.zeros((N, 3))

    for i in range(1, N):
        placed = False
        for _ in range(MAX_ATTEMPTS):
            step = cp.random.randn(3)
            step /= cp.linalg.norm(step)
            candidate = x[i-1] + step

            if i > 1:
                dists = cp.linalg.norm(x[:i] - candidate, axis=1)
                if cp.any(dists < r):
                    continue

            x[i] = candidate
            placed = True
            break

        if not placed:
            return None  # failed construction

    x -= cp.mean(x, axis=0)
    return x

# ============================================================
# CURVATURE ENERGY
# ============================================================

def curvature_energy(x):
    dx = cp.roll(x, -1, 0) - x
    ddx = cp.roll(x, -1, 0) - 2*x + cp.roll(x, 1, 0)

    num = cp.linalg.norm(cp.cross(dx, ddx), axis=1)
    den = cp.maximum(cp.linalg.norm(dx, axis=1), 1e-3)**3
    return cp.mean(num**2 / den**2)

# ============================================================
# EARLY IRREVERSIBLE CURVATURE FLOW
# ============================================================

def early_flow(x, steps=STEPS):
    energies = []

    for _ in range(steps):
        dx = cp.roll(x,-1,0) - x
        ddx = cp.roll(x,-1,0) - 2*x + cp.roll(x,1,0)
        grad = cp.cross(dx, ddx)

        grad = cp.clip(grad, -5, 5)
        x -= DT * grad
        x -= cp.mean(x, axis=0)

        energies.append(curvature_energy(x))

    return x, cp.array(energies)

# ============================================================
# ENERGY TREND TEST (KEY PRUNING CRITERION)
# ============================================================

def is_wct_admissible(E):
    """
    Reject chains that:
    - blow up
    - oscillate wildly
    - fail to show early descent
    """
    if cp.isnan(E[-1]) or cp.isinf(E[-1]):
        return False

    # energy must not explode
    if E[-1] > 5 * E[0]:
        return False

    # require net downward trend
    slope = cp.polyfit(cp.arange(len(E)), E, 1)[0]
    if slope > 0:
        return False

    return True

# ============================================================
# MAIN PRUNING EXPERIMENT
# ============================================================

def main():
    print("\n=== WCT EARLY PROTEIN PRUNING TEST (FINAL) ===\n")

    constructed = 0
    geom_failed = 0
    wct_reject = 0
    survivors = 0

    while constructed < BATCH:
        x = random_self_avoiding_chain(N)
        if x is None:
            geom_failed += 1
            continue

        constructed += 1

        xF, E = early_flow(x)

        if not is_wct_admissible(E):
            wct_reject += 1
            continue

        survivors += 1

    print(f"Target chains        : {BATCH}")
    print(f"Geometry failures    : {geom_failed}")
    print(f"WCT rejected early   : {wct_reject}")
    print(f"WCT survivors        : {survivors}")
    print(f"Survival fraction    : {survivors / BATCH:.4f}\n")

    print("Interpretation:")
    print("- <1%  : decisive physical pruning (beats brute force)")
    print("- 1–5% : strong pruning (real advantage)")
    print("- >10% : weak pruning (no AF-level win)\n")

if __name__ == "__main__":
    main()
