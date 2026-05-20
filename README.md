# Protein Folding

A compact protein-folding research repository centered on experimentally resolved protein structure data. The current project begins with the classic **1CRN crambin** structure, a small plant protein often used as a benchmark example for structure parsing, visualization, folding geometry, and coordinate-based analysis.

## Overview

This repository is intended as a starting point for exploring protein structure through empirical coordinate data rather than abstract sequence-only models. It can be used to inspect atomic geometry, residue layout, secondary structure, disulfide bonding, spatial constraints, and possible folding-pattern signatures.

The initial dataset is based on **crambin**, a 46-residue hydrophobic plant seed protein from *Crambe hispanica* subsp. *abyssinica*. Crambin is useful because it is small, well-characterized, and experimentally resolved at high atomic resolution.

## Research Goals

- Parse protein structure files and extract atom-level coordinates
- Study residue geometry, bond distances, angles, and spatial constraints
- Visualize protein folding paths and compact 3D structure
- Test folding metrics against known experimental coordinates
- Explore harmonic, spectral, or coherence-based signatures in protein geometry
- Build toward reproducible protein-folding simulation and validation tools

## Possible Uses

This repository can support experiments such as:

- PDB parsing and coordinate extraction
- Alpha-carbon backbone reconstruction
- Distance-matrix generation
- Contact-map analysis
- Secondary-structure inspection
- Disulfide-bond geometry checks
- Folding-energy proxy experiments
- Graph-based residue network analysis
- Spectral or eigenmode analysis of protein geometry

## Suggested Workflow

Clone the repository:

```bash
git clone https://github.com/rickyjreyes/protein-folding.git
cd protein-folding
```

Create a Python environment:

```bash
python -m venv .venv
```

Activate it:

```bash
# macOS/Linux
source .venv/bin/activate

# Windows
.venv\Scripts\activate
```

Install common structural-biology tools:

```bash
pip install numpy scipy matplotlib biopython
```

Example future scripts:

```bash
python analyze_structure.py
python generate_contact_map.py
python visualize_backbone.py
```

## Recommended Project Structure

```text
protein-folding/
├── data/                  # PDB or structure files
├── scripts/               # analysis and visualization scripts
├── results/               # generated plots, maps, and metrics
├── README.md
└── requirements.txt
```

## Future Development

Planned additions may include:

- A parser for PDB atom and residue records
- Backbone and side-chain geometry extraction
- Contact-map and distance-matrix generation
- Folding-score comparison against known structures
- 3D visualization utilities
- Spectral/eigenmode analysis of protein coordinate graphs
- Energy-landscape and constraint-satisfaction experiments

## Notes

This repository is research-oriented and experimental. It is not yet a production protein-folding model. The goal is to build clear, testable tools for comparing folding hypotheses against real structural data.

## Tags

`protein-folding` `structural-biology` `pdb-analysis` `scientific-computing` `bioinformatics`
