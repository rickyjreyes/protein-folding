import numpy as np

def alpha_geometric(eta):
    kappa_em = eta / (1 + eta)
    return kappa_em**2 / (4*np.pi)

eta_star = 1.175096  # from step 1
alpha_geom = alpha_geometric(eta_star)
alpha_exp = 7.2973525693e-3

print("STEP 2 — Fine structure scaling")
print(f"α_geom = {alpha_geom:.6e}")
print(f"α_exp  = {alpha_exp:.6e}")
print(f"ratio  = {alpha_geom/alpha_exp:.2f}")
print("STATUS = correct order, missing channel projection")
