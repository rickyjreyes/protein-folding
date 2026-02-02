import numpy as np

# neutrino sector
m_active = 0.050      # eV (normal ordering scale)
spin = 0.5
k = 2                # same discrete sector

def ghost_mode_energy(k, spin):
    """
    Ghost-mode neutrino mass from curvature decoupling.
    """
    K2 = 2*spin / (2*spin + 1)   # = 1/2
    return m_active * K2 / k

E_ghost = ghost_mode_energy(k, spin)

# oscillation observable
delta_m2 = E_ghost**2

print("STEP 6 — JUNO FALSIFIER")
print(f"ghost-mode energy     = {E_ghost:.6f} eV")
print(f"Δm²_ghost             = {delta_m2:.2e} eV²")
print("")
print("FALSIFIABLE STATEMENT:")
print(f"JUNO must see an oscillation distortion at Δm² ≈ {delta_m2:.2e} eV²")
print("STATUS = single-number experimental prediction")
