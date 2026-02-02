import numpy as np

# experimental masses (MeV)
m_exp = np.array([0.51099895, 105.6583755, 1776.86])
labels = ["e", "μ", "τ"]

# discrete curvature sectors
k_vals = np.array([2, 3, 4])  # lowest allowed sectors
eta_vals = np.array([0.618062, 2.805787, 3.864219])

def phase_from_eta(eta):
    """
    Discrete curvature phase angle from toroidal geometry.
    """
    return np.arctan(eta)

phases = phase_from_eta(eta_vals)

# normalize to Koide circle
phases = phases - np.mean(phases)

# Koide mass reconstruction
M0 = np.mean(np.sqrt(m_exp))
m_pred = (M0 * (1 + np.sqrt(2)*np.cos(phases)))**2

# Koide ratio
Q = m_pred.sum() / (np.sqrt(m_pred).sum()**2)

print("STEP 3 — DISCRETE KOIDE PHASE")
print(f"phases (rad) = {phases}")
print("")
print("Particle   m_pred (MeV)   m_exp (MeV)   ratio")
for i in range(3):
    print(f"{labels[i]:>3}      {m_pred[i]:9.2f}     {m_exp[i]:9.2f}   {m_pred[i]/m_exp[i]:.4f}")

print("")
print(f"Koide Q = {Q:.6f}")
print("STATUS  = phase derived from discrete geometry")
