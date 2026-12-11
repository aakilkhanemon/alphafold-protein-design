# Structural De-Orphanization and Evolutionary Bottleneck Profiling of *Pseudomonas putida* SKC17646

[![License: MIT](https://img.shields.io/badge/License-MIT-brightgreen.svg)](LICENSE)
[![Python 3.12+](https://img.shields.io/badge/Python-3.12%2B-blue.svg)](https://www.python.org/)
[![RDKit 2026.03](https://img.shields.io/badge/RDKit-2026.03-orange.svg)](https://www.rdkit.org/)

Reproducible computational workflow and analysis scripts for structural de-orphanization, zero-shot mutational fitness profiling, dual-pocket virtual screening, triplicate all-atom molecular dynamics, free-energy landscape (FEL) projections, and `gmx_MMPBSA` energetic decomposition of *Pseudomonas putida* protein `SAMN05216307_4587` (NCBI Accession: **SKC17646**, 774 amino acids).

<p align="center">
  <img src="assests/Graphical_Architecture.png" alt="Lead Scoring Pipeline
" width="850">
</p>

---

## Overview & Scientific Scope

This repository supports the study *"Structural De-Orphanization and Evolutionary Bottleneck Profiling of Pseudomonas putida Transcriptional Regulator SKC17646: Deep-Learning Target Validation and Dual-Pocket Inhibitor Discovery."* AlphaFold3 modeling (pTM} = 0.89) and Foldseek alignment place SKC17646 as a multi-domain ortholog of the *Pseudomonas aeruginosa* Tex transcriptional accessory factor (PDB ID: `3BZC`, chain A), featuring a high-confidence core (pLDDT} > 90 across residues ~1–650, cross-domain PAE < 5.0 Angstrom) and a low-confidence disordered C-terminal segment (pLDDT} < 50).

The workflow integrates:
* Zero-shot mutational fitness scoring via ESM-2 (`esm2_t36_3B_UR50D` / 3B parameters) to pinpoint evolutionarily constrained cold-spots (Delta \log \mathcal{L} < -4.5)
* Cavity detection and druggability ranking via P2Rank and FPocket across the S1 RNA-binding groove (**Pocket 1**) and YqgF-like catalytic region (**Pocket 2**)
* Structure-based virtual screening of 15,000 filtered compounds using AutoDock Vina (`v1.2.5`, exhaustiveness `32`)
* Triplicate unrestrained all-atom molecular dynamics (`3 × 200 ns` per system = `1.8 µs` aggregate across apo and inhibitor-bound states) in GROMACS (`v2023.2`, CHARMM36m / TIP3P / `0.15 M NaCl`)
* Backbone C-alpha Principal Component Analysis (PCA), 2D Free-Energy Landscapes (FEL), and `gmx_MMPBSA` effective binding enthalpy / per-residue decomposition over the final `50 ns` of converged trajectories

> **Modeling Notes:** Net Delta G_bind values reported from `gmx_MMPBSA` represent continuum-solvent effective enthalpies (Delta E_MM}} + Delta G_solv) without normal-mode configurational entropy (-T Delta S). Low-confidence disordered terminal coordinates should be truncated or handled explicitly prior to explicit-solvent MD so flexible tail collapse does not obscure pocket dynamics.

---

## Directory Layout:
---

```text
pseudomonas-regulator-deorphanization/
├── README.md
├── LICENSE
├── environment.yml
├── pyproject.toml
├── .gitignore
├── data/
│   ├── raw/
│   │   ├── SKC17646_774aa.fasta
│   │   └── ligands_15k_filtered.smi
│   ├── processed/
│   │   ├── af3_skc17646_core_1_650.pdb
│   │   ├── esm2_3b_mutation_delta_logL.csv
│   │   └── pockets_p2rank_fpocket.csv
│   └── docking/
│       ├── pocket1_s1_top_poses.pdbqt
│       └── pocket2_yqgf_top_poses.pdbqt
├── scripts/
│   ├── 01_esm2_fitness_scan.py
│   ├── 02_foldseek_and_pockets.py
│   ├── 03_vina_screening_triage.py
│   ├── 04_md_prep_and_run.sh
│   ├── 05_pca_fel_analysis.py
│   └── 06_mmpbsa_decomposition.py
├── md_runs/
│   ├── apo_core/
│   │   ├── rep1/
│   │   ├── rep2/
│   │   └── rep3/
│   ├── complex1_s1_inhibitor/
│   │   ├── rep1/
│   │   ├── rep2/
│   │   └── rep3/
│   └── complex2_yqgf_inhibitor/
│       ├── rep1/
│       ├── rep2/
│       └── rep3/
├── results/
│   ├── tables/
│   │   ├── table1_target_quality.csv
│   │   ├── table2_cavity_druggability.csv
│   │   └── table3_screening_mmpbsa.csv
│   └── figures/
│       ├── fig1_structure_esm2.png
│       ├── fig2_pockets.png
│       ├── fig3_docking_interactions.png
│       ├── fig4_md_convergence.png
│       └── fig5_fel_mmpbsa.png
└── tests/
    ├── test_esm2_parser.py
    └── test_trajectory_metrics.py
```o-build-isolation
