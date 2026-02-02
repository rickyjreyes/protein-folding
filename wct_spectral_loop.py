import cupy as cp

# ============================================================
# Stable Spectral WCT Loop Evolution
# ============================================================

class SpectralLoop:
    def __init__(self, K=30, seed="trefoil"):
        self.K = K
        self.c = cp.zeros((K, 3), dtype=cp.complex128)

        if seed == "circle":
            self.c[1, 0] = 1.0
            self.c[1, 1] = 1.0j

        elif seed == "trefoil":
            self.c[2, 0] = 1.0
            self.c[3, 1] = 0.7
            self.c[5, 2] = 0.5

        else:
            raise ValueError("Unknown seed")

    # --------------------------------------------------------
    # Reparameterization-safe curvature energy
    # --------------------------------------------------------

    def energy(self):
        k = cp.arange(self.K)
        weight = k**2 * (k**2 - 1)
        mode_power = cp.sum(cp.abs(self.c)**2, axis=1)
        return cp.sum(weight * mode_power)

    # --------------------------------------------------------
    # Stable spectral evolution
    # --------------------------------------------------------

    def evolve(self, steps=5000, k_cut=10):
        K = self.K

        # CFL-safe timestep
        dt = 0.05 / (K**4)

        k = cp.arange(K)
        weight = k**2 * (k**2 - 1)
        uv = (k / k_cut)**8

        print(f"Using dt = {dt:.2e}")

        for step in range(steps):
            grad = (weight[:, None] + uv[:, None]) * self.c

            self.c -= dt * grad

            # Hard UV clipping (physical: finite resolution)
            self.c[k > k_cut] *= 0.99

            if step % 200 == 0:
                E = self.energy()
                print(f"step {step:4d} | E = {float(E):.6f}")

        return float(self.energy())


# ============================================================
# RUN
# ============================================================

if __name__ == "__main__":
    loop = SpectralLoop(K=30, seed="trefoil")

    print("\n=== STABLE SPECTRAL WCT EVOLUTION (FIXED) ===")
    print("Initial energy:", float(loop.energy()))

    final_E = loop.evolve(
        steps=5000,
        k_cut=10
    )

    print("Final energy:", final_E)
