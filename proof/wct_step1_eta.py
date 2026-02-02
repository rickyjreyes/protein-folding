import numpy as np

# discrete spin sector (fixed by fermion topology)
SPIN = 0.5

def curvature_integral(eta, m=1):
    """
    Curvature integral with DISCRETE winding.
    No collapse allowed.
    """
    if eta <= 0:
        return np.inf

    # geometric curvature
    geom = 1 + eta**2 * m**2

    # discrete spin holonomy (quantized)
    spin_term = (2*SPIN)**2 / eta**2

    return 2*np.pi * np.sqrt(geom + spin_term)

def discrete_residual(eta, k=1, m=1):
    """
    Exact discrete locking condition.
    """
    return curvature_integral(eta, m) - 2*np.pi*k

etas = np.linspace(0.01, 5.0, 20000)

solutions = []

for k in range(1, 6):
    vals = np.array([abs(discrete_residual(e, k)) for e in etas])
    idx = np.argmin(vals)
    eta_k = etas[idx]
    res = discrete_residual(eta_k, k)
    solutions.append((k, eta_k, res))

print("DISCRETE CURVATURE LOCKING SOLUTIONS")
print("------------------------------------")
for k, eta_k, res in solutions:
    print(f"k={k}  η*={eta_k:.6f}  residual={res:.2e}")
