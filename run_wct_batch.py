import subprocess
import csv
import sys
import os

PDBS = {
    "1CRN.pdb": "unknot",
    "1UBQ.pdb": "unknot",
    "1J85.pdb": "trefoil",
    "1Z3H.pdb": "trefoil",
    "1XD3.pdb": "figure8",
}

OUTFILE = "wct_results.csv"

def run(pdb):
    proc = subprocess.run(
        ["python", "wct_protein_spectral.py", pdb],
        capture_output=True,
        text=True
    )
    return proc.stdout

def extract(stdout):
    E, L = None, None
    for line in stdout.splitlines():
        if line.startswith("Final energy"):
            E = float(line.split(":")[1])
        if line.startswith("Final length"):
            L = float(line.split(":")[1])
    return E, L

with open(OUTFILE, "w", newline="") as f:
    writer = csv.writer(f)
    writer.writerow(["PDB", "Topology", "FinalEnergy", "FinalLength", "E_per_L"])

    for pdb, topo in PDBS.items():
        print(f"Running {pdb}...")
        out = run(pdb)
        E, L = extract(out)
        if E is None:
            print(out)
            sys.exit("Failed to parse output")
        writer.writerow([pdb, topo, E, L, E/L])

print(f"Results written to {OUTFILE}")
