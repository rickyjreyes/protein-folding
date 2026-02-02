import pandas as pd
import matplotlib.pyplot as plt

df = pd.read_csv("wct_results.csv")

groups = df.groupby("Topology")

plt.figure(figsize=(7,5))

for name, g in groups:
    plt.scatter(
        [name]*len(g),
        g["E_per_L"],
        s=80,
        label=name
    )

plt.ylabel("Normalized Curvature Energy  ⟨κ²⟩ = E / L")
plt.title("WCT Spectral Topology Bands")
plt.grid(True, alpha=0.3)
plt.tight_layout()
plt.show()
