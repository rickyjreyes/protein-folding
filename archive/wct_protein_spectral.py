import cupy as cp
import numpy as np

# ============================================================
# PDB LOADER (Cα TRACE ONLY)
# ============================================================

def load_ca_trace(pdb_file):
    coords = []
    with open(pdb_file, "r") as f:
        for line in f:
            if line.startswith("ATOM") and line[12:16].strip() == "CA":
                x = float(line[30:38])
                y = float(line[38:46])
                z = float(line[46:54])
                coords.append([x, y, z])
    if len(coords) < 10:
        raise ValueError("Too few Cα atoms")
    return cp.asarray(coords, dtype=cp.float64)

# ============================================================
# GEOMETRY
# ============================================================

def arc_length(x):
    dx = cp.diff(x, axis=0, append=x[:1])
    return cp.sum(cp.linalg.norm(dx, axis=1))

def curvature(x):
    dx = cp.gradient(x, axis=0)
    ddx = cp.gradient(dx, axis=0)

    cross = cp.cross(dx, ddx)
    num = cp.linalg.norm(cross, axis=1)
    denom = cp.linalg.norm(dx, axis=1)**3 + 1e-12
    return num / denom

# ============================================================
# SPECTRAL LOOP CLASS
# ============================================================

class SpectralLoop:
    def __init__(self, x):
        self.x = x.copy()
        self.N = x.shape[0]

        self.k = cp.fft.fftfreq(self.N, d=1.0)

    def curvature_energy(self):
        kappa = curvature(self.x)
        return cp.sum(kappa**2)

    def length(self):
        return arc_length(self.x)

    def smooth(self, alpha=0.1):
        Xk = cp.fft.fft(self.x, axis=0)
        damp = cp.exp(-alpha * (self.k[:, None]**4))
        self.x = cp.real(cp.fft.ifft(Xk * damp, axis=0))

    def step(self, dt):
        dx = cp.gradient(self.x, axis=0)
        ddx = cp.gradient(dx, axis=0)
        dddx = cp.gradient(ddx, axis=0)

        flow = -dddx
        self.x += dt * flow
        self.smooth(alpha=0.05)

# ============================================================
# EVOLUTION DRIVER
# ============================================================

def evolve(loop, steps=3000, dt=5e-7, log_every=200):
    print("\n=== WCT PROTEIN SPECTRAL EVOLUTION ===")
    print(f"Initial energy: {float(loop.curvature_energy()):.6f}")
    print(f"Initial length: {float(loop.length()):.3f}")

    for i in range(steps):
        loop.step(dt)

        if i % log_every == 0:
            E = float(loop.curvature_energy())
            L = float(loop.length())
            print(f"step {i:5d} | E = {E:10.6f} | L = {L:8.3f}")

    print("\nFinal energy:", float(loop.curvature_energy()))
    print("Final length:", float(loop.length()))

# ============================================================
# MAIN
# ============================================================

if __name__ == "__main__":
    import sys

    if len(sys.argv) < 2:
        print("Usage: python wct_protein_spectral.py protein.pdb")
        sys.exit(1)

    pdb = sys.argv[1]

    ca = load_ca_trace(pdb)

    # Close the loop gently (physical — peptide continuity)
    ca = cp.concatenate([ca, ca[:1]], axis=0)

    loop = SpectralLoop(ca)
    evolve(loop)
