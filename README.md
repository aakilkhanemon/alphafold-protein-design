# Structural De-Orphanization and Evolutionary Bottleneck Profiling of *Pseudomonas putida* SKC17646

Reproducible computational workflow and analysis scripts for structural de-orphanization, zero-shot mutational fitness profiling, dual-pocket virtual screening, triplicate all-atom molecular dynamics, free-energy landscape (FEL) projections, and `gmx_MMPBSA` energetic decomposition of *Pseudomonas putida* protein `SAMN05216307_4587` (NCBI Accession: **SKC17646**, 774 amino acids)[cite: 1, 3].

---

## 1. Overview & Scientific Scope

This repository supports the study *"Structural De-Orphanization and Evolutionary Bottleneck Profiling of Pseudomonas putida Transcriptional Regulator SKC17646: Deep-Learning Target Validation and Dual-Pocket Inhibitor Discovery."* AlphaFold3 modeling ($\text{pTM} = 0.89$) and Foldseek alignment place SKC17646 as a multi-domain ortholog of the *Pseudomonas aeruginosa* Tex transcriptional accessory factor (PDB ID: `3BZC`, chain A), featuring a high-confidence core ($\text{pLDDT} > 90$ across residues ~1–650, cross-domain $\text{PAE} < 5.0\text{ \AA}$) and a low-confidence disordered C-terminal segment ($\text{pLDDT} < 50$).

The workflow integrates:
* Zero-shot mutational fitness scoring via ESM-2 (`esm2_t36_3B_UR50D` / 3B parameters) to pinpoint evolutionarily constrained cold-spots ($\Delta \log \mathcal{L} < -4.5$)
* Cavity detection and druggability ranking via P2Rank and FPocket across the S1 RNA-binding groove (**Pocket 1**) and YqgF-like catalytic region (**Pocket 2**)
* Structure-based virtual screening of 15,000 filtered compounds using AutoDock Vina (`v1.2.5`, exhaustiveness `32`)
* Triplicate unrestrained all-atom molecular dynamics (`3 × 200 ns` per system = `1.8 µs` aggregate across apo and inhibitor-bound states) in GROMACS (`v2023.2`, CHARMM36m / TIP3P / `0.15 M NaCl`)
* Backbone $\text{C}\alpha$ Principal Component Analysis (PCA), 2D Free-Energy Landscapes (FEL), and `gmx_MMPBSA` effective binding enthalpy / per-residue decomposition over the final `50 ns` of converged trajectories

> **Modeling Notes:** Net $\Delta G_{\text{bind}}$ values reported from `gmx_MMPBSA` represent continuum-solvent effective enthalpies ($\Delta E_{\text{MM}} + \Delta G_{\text{solv}}$) without normal-mode configurational entropy ($-T\Delta S$). Low-confidence disordered terminal coordinates should be truncated or handled explicitly prior to explicit-solvent MD so flexible tail collapse does not obscure pocket dynamics[cite: 1].

---

## 2. Environment Setup & Reproducibility

### Python & Conda Environment
Create and activate the environment using `environment.yml` (Mamba is recommended for faster dependency resolution):

```bash
conda env create -f environment.yml
conda activate skc17646-deorphan
pip install -e . --no-build-isolation
