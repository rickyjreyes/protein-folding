import cupy as cp
import numpy as np

# ============================================================
# CONFIG
# ============================================================

PDB_PATH = "1UBQ.pdb"
TRIALS = 512

WINDOW = 8              # local secondary-structure scale
STEP = 1
MIN_SEGMENTS = 2

TOL = 0.35              # radians
TWO_PI = 2 * cp.pi

cp.random.seed(0)

# ============================================================
# PDB LOADER (CA ONLY)
# ============================================================

def load_ca_from_pdb(path):
    ca = []
    with open(path) as f:
        for line in f:
            if line.startswith("ATOM") and line[12:16].strip() == "CA":
                ca.append([
                    float(line[30:38]),
                    float(line[38:46]),
                    float(line[46:54]),
                ])
    x = np.array(ca)
    x -= x.mean(axis=0)
    return cp.asarray(x)

# ============================================================
# RANDOM CONTROL
# ============================================================

def random_chain(N):
    x = cp.cumsum(cp.random.randn(N, 3), axis=0)
    x -= cp.mean(x, axis=0)
    return x

# ============================================================
# DISCRETE DIHEDRAL TRANSPORT (CA-ONLY)
# ============================================================

def dihedral_angles(x):
    """
    Compute discrete CA-based dihedral angles.
    An open-chain Cα pseudo-dihedral proxy, not physical frame holonomy.
    Adjacent coincident/collinear bonds are geometric degeneracies; 1e-8
    regularization selects a numerical convention there.
    """
    b1 = x[1:-2] - x[:-3]
    b2 = x[2:-1] - x[1:-2]
    b3 = x[3:]   - x[2:-1]

    # Normalize
    b1 /= cp.linalg.norm(b1, axis=1, keepdims=True) + 1e-8
    b2 /= cp.linalg.norm(b2, axis=1, keepdims=True) + 1e-8
    b3 /= cp.linalg.norm(b3, axis=1, keepdims=True) + 1e-8

    n1 = cp.cross(b1, b2)
    n2 = cp.cross(b2, b3)

    n1 /= cp.linalg.norm(n1, axis=1, keepdims=True) + 1e-8
    n2 /= cp.linalg.norm(n2, axis=1, keepdims=True) + 1e-8

    m1 = cp.cross(n1, b2)

    x_val = cp.sum(n1 * n2, axis=1)
    y_val = cp.sum(m1 * n2, axis=1)

    return cp.arctan2(y_val, x_val)

def dihedral_transport_closes_symmetric(x):
    """Opt-in symmetric circle-distance test of the open-chain angle sum.

    Only the threshold geometry is repaired; summed pseudo-dihedrals
    do not become true closed-loop frame holonomy. The legacy one-sided
    function remains unchanged for historical result reproduction.
    """
    phi = cp.sum(dihedral_angles(x))
    r = cp.mod(phi, TWO_PI)
    return cp.minimum(r, TWO_PI - r) < TOL

def dihedral_transport_closes(x):
    """
    One-sided numerical near-2π test of summed principal-branch
    pseudo-dihedrals. An open window passing it is not loop holonomy.
    """
    phis = dihedral_angles(x)
    total = cp.sum(phis)

    return cp.abs(cp.mod(total, TWO_PI)) < TOL

# ============================================================
# SEGMENT-WISE TEST
# ============================================================

def count_coherent_segments(x):
    N = len(x)
    count = 0

    for i in range(0, N - WINDOW + 1, STEP):
        seg = x[i:i+WINDOW]
        if dihedral_transport_closes(seg):
            count += 1

    return count

# ============================================================
# MAIN
# ============================================================

def main():
    print("\n=== WCT PDB DIHEDRAL TRANSPORT PRUNING TEST ===\n")

    # Real protein
    x_pdb = load_ca_from_pdb(PDB_PATH)
    N = len(x_pdb)

    pdb_segments = count_coherent_segments(x_pdb)
    pdb_survives = pdb_segments >= MIN_SEGMENTS

    # Random controls
    random_survivors = 0
    random_segments = []

    for _ in range(TRIALS):
        x = random_chain(N)
        c = count_coherent_segments(x)
        random_segments.append(c)
        if c >= MIN_SEGMENTS:
            random_survivors += 1

    random_segments = cp.asarray(random_segments)

    print(f"PDB file              : {PDB_PATH}")
    print(f"Backbone length       : {N}")
    print(f"PDB coherent segments : {pdb_segments}")
    print(f"PDB survives          : {bool(pdb_survives)}\n")

    print(f"Random trials         : {TRIALS}")
    print(f"Random survivors      : {random_survivors}")
    print(f"Random survival %     : {random_survivors / TRIALS:.3f}")
    print(f"Random ⟨segments⟩     : {float(cp.mean(random_segments)):.2f}")
    print(f"Random max segments   : {int(cp.max(random_segments))}\n")

    print("Interpretation:")
    print("- This sums regularized pseudo-dihedrals, not ordered frame holonomy")
    print("- Passing the modular test on an open segment does not imply loop holonomy")
    print("- Rate differences are exploratory, not a demonstrated selection law")
    print("- No biological or physical selection mechanism follows from this proxy\n")

if __name__ == "__main__":
    main()
