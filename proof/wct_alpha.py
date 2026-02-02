import numpy as np

# constants
ALPHA_EXP = 7.2973525693e-3

# discrete geometry from Step 1
eta = 0.618062        # k = 2 solution
k = 2
spin = 0.5

def curvature_components(eta):
    """
    Split total curvature into EM-active and inert channels.
    EM couples only to U(1) phase curvature (poloidal).
    """
    # total curvature (dimensionless)
    sigma_total_sq = 1 + eta**2

    # EM projection operator (U(1) sector only)
    P_em = eta**2 / (1 + eta**2)

    sigma_em_sq = P_em * sigma_total_sq
    sigma_inert_sq = sigma_total_sq - sigma_em_sq
    return sigma_em_sq, sigma_inert_sq

sigma_em_sq, sigma_inert_sq = curvature_components(eta)

# fine-structure constant from EM curvature only
alpha_geom = sigma_em_sq / (4 * np.pi)

print("STEP 2 — EM CHANNEL PROJECTION")
print(f"η*              = {eta}")
print(f"σ_EM²           = {sigma_em_sq:.6f}")
print(f"α_geom          = {alpha_geom:.6e}")
print(f"α_exp           = {ALPHA_EXP:.6e}")
print(f"ratio           = {alpha_geom/ALPHA_EXP:.4f}")
print("STATUS          = channel-projected (no tuning)")
