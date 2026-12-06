# TB-Dynamic-Selectivity (v4.0)

**Heuristic docking-based screening and scoring audit for *Mycobacterium tuberculosis* InhA (PDB 4TZK)**

📄 **[Audit report (PDF)](./MTB-NL4_Computational_Screening_Summary_Report.pdf)** · Author: Navneet Dwivedi · Target: InhA (UniProt P9WGR1, wild type) · Computational lead hypothesis: MTB-NL4

> **Scope and status.** This repository contains computational work only: AutoDock Vina docking poses, a heuristic v4.0 score built on those poses, and RDKit property calculations. It contains **no experimental binding or activity data for new compounds**, **no completed molecular dynamics (MD) production trajectories**, and **no selectivity data**. The 100 ns, 310 K MD runs are planned, not done. On the current benchmark the v4.0 score does not outperform static Vina docking.

## Contents
- [Score definition (v4.0)](#score-definition-v40)
- [Current results](#current-results)
- [Known limitations](#known-limitations)
- [Superseded results](#superseded-results)
- [Repository layout](#repository-layout)
- [Quickstart](#quickstart)
- [Third-party data](#third-party-data)
- [License](#license)

## Score definition (v4.0)

Eq. 1: score relative to the reference ligand 641 (4TZK)

$$S = w_1\left(\langle \Delta E\rangle_t - \langle \Delta E\rangle_{\mathrm{ref}}\right) - w_2\, RT\ln\frac{\langle f_{\mathrm{key}}\rangle_t+\epsilon}{\langle f_{\mathrm{key}}\rangle_{\mathrm{ref}}+\epsilon} - w_3\, RT\left(\frac{\langle \mathrm{SASA}_{\mathrm{bur}}\rangle_t}{\mathrm{SASA}_{\mathrm{lig}}}-\frac{\langle \mathrm{SASA}_{\mathrm{bur}}\rangle_{\mathrm{ref}}}{\mathrm{SASA}_{\mathrm{lig}}}\right)$$

Parameters: w₁ = 1.0, w₂ = 1.0, w₃ = 1.5 (fixed heuristic values, not fitted), ε = 0.02, RT = 0.616 kcal/mol (310 K). Gate: if ⟨ΔE⟩_t > 0 kcal/mol, S = 10⁶ (ranked last).

Eq. 2: Boltzmann averaging over the 9 Vina poses of each ligand

$$P_n=\frac{\exp[-(E_n-E_{\min})/RT]}{\sum_i \exp[-(E_i-E_{\min})/RT]},\qquad \langle X\rangle=\sum_n P_n X_n$$

X is the Vina score (ΔE), f_key, or SASA_bur. This weights docking poses, not MD frames.

Definitions:
- **f_key**: per-pose mean, over ligand heavy atoms, of a smooth Tyr158 contact weight w(d) = clip((4.2 − d)/1.2, 0, 1), where d is the distance to the nearest Tyr158 heavy atom.
- **SASA_bur** = SASA_free − SASA_bound (ligand; receptor heavy atoms within 10 Å).

Eq. 3: heuristic residence-time index (arbitrary units)

$$\tau_{\mathrm{est}} = \tau_0 \exp\left(-\frac{S}{RT}\right),\qquad \tau_0 = 1$$

This is monotone in S, so its AUC equals that of S. It is not a measured residence time.

Known normalization issue: both burial terms in the code divide by the candidate's own SASA_lig, and the reference's own SASA_lig is not used. This is disclosed and not yet corrected.


## Current results

Benchmark: 31 co-crystal InhA inhibitors (wild type, InChIKey-checked against RCSB; reference 641 and EEH excluded) vs 60 property-matched decoys with ZINC IDs (DUD-E-derived). Scores are Vina mode 1 and S over 9 poses. Bootstrap 95% CIs from 2000 resamples.

| Subset | Actives / decoys | Vina AUC [95% CI] | v4.0 S AUC [95% CI] |
|---|---|---|---|
| All | 31 / 60 | 0.765 [0.652–0.863] | 0.767 [0.658–0.865] |
| MW 280–420 | 26 / 57 | 0.812 [0.706–0.896] | 0.823 [0.723–0.903] |
| MW 260–440 | 28 / 60 | 0.819 [0.716–0.904] | 0.817 [0.719–0.902] |

- Both methods are clearly above random (permutation p < 0.001) and are not distinguishable from each other (overlapping CIs).
- ε sensitivity (0.001 / 0.02 / 0.05): S AUC 0.763 / 0.767 / 0.768. The effect is negligible.
- Weight calibration (200 stratified splits, 30% test, grid search on the training fold): training-chosen weights give test AUC 0.74 [0.58–0.87]; fixed (1, 1, 1.5) gives 0.77 [0.60–0.89]. The chosen weights were unstable, so the weights are kept fixed and the score is not calibrated.
- These AUCs measure separation of co-crystal ligands from property-matched decoys. They do not measure potency.

**Redocking control** (each structure docked into its own receptor; 641 into the common receptor; RDKit CalcRMS on heavy atoms, bond orders from the SMILES template, no alignment):

| Ligand (PDB) | RMSD (Å) | Result |
|---|---|---|
| 641 (4TZK, common receptor) | 0.23 | reproduced |
| PT119 (4OIM) | 0.65 | reproduced |
| PT70 (2X23) | 0.71 | reproduced |
| Triclosan (1P45, residue 400) | 5.13 | not reproduced |
| NITD-916 (4R9S) | 8.02 | not reproduced |
| GSK625 (5JFO) | 8.59 | not reproduced |
| 4PI (2NSD) | 9.35 | not reproduced |

Pose reproduction is validated for 3 of 7 verified ligands. Docking poses are used here as ranking inputs, not as reliable binding modes.

**MTB-NL4** (9 Vina poses, common receptor, docking only): ⟨ΔE⟩ = −8.23 kcal/mol, ⟨f_key⟩ = 0.076, ⟨SASA_bur⟩ = 460 Å², S = +1.74 (weaker than reference 641). An earlier S ≈ 2.26 used a hard 3.5 Å contact cutoff and is superseded.

**EEH (PDB 5G0S)**: stereochemistry from the RCSB InChI; Vina mode 1 = −9.93 kcal/mol; S = +0.07. Activity against InhA is not reported in the sources used, so EEH is excluded from the benchmark.

**Analogues (computational proposals only)**: four MTB-NL4 variants, A (+F on pyridine), B (+OH on the anilide ring), C (+CF₃ on pyridine), and D (+NH₂ on pyridine), with RDKit properties (Crippen cLogP 4.3–5.7). None is yet in the 2.5–3.8 cLogP range. None has been docked, synthesized, or tested.

**Reference compounds (report Table 2)**: PT70 values come from the full text of Luckner et al. 2010 (K₁ = 22 pM; residence time 24 min; IC₅₀ = 5.3 nM at 10 nM InhA and 50.3 nM at 100 nM InhA; Kᵢ^app = 7.8 nM). NITD-916 IC50 (570 ± 40 nM) is verified from Table 3 of Manjunatha et al. 2015. GSK693 IC50 (7 nM) is verified from Table 3 and GSK625 IC50 (2 nM) from Table 1 of Martínez-Hoyos et al. 2016; GSK693 has no structure in this work. Triclosan K_i values (8.5 µM, Kuo et al. 2003; 0.22 µM, Parikh et al. 2000) come from the paper texts and differ about 40-fold; this is unresolved. GEQ IC50 (0.16 µM Results text; 0.15 µM Methods text) of Kuo et al. 2003 is taken from the text; its Table II graphic was not checked. Pyrrolidine-1 (641) racemate IC50 is 0.39 µM (Table 1, He et al. 2006). The two Table 6 enantiomer values (0.20 µM and 8.16 µM) are not yet assigned to 641, because the paper's enantiomer labels could not be checked.

## Known limitations

- Static docking poses only. The 9-pose Boltzmann ensemble is not an MD ensemble.
- Pose reproduction fails for 4 of 7 verified ligands (5–9 Å).
- The v4.0 score is not shown to beat static Vina; the AUC difference is within noise.
- Weights are fixed heuristics, and their calibration did not generalize within the benchmark.
- Burial-term normalization inconsistency (see above).
- The benchmark is small (31 actives). Decoys are property-matched, not experimentally confirmed inactives.
- Human off-target selectivity has not been computed.
- No MD production run has been performed. The MD pilot in `scripts/md/` is incomplete (the protein `pdb2gmx` step fails on the current setup), no GPU is available, and no MD result is reported.
- The receptor preparation script for `inha_receptor.pdbqt` is not in the repository, so docking results cannot be regenerated from the repository alone.
- Table 2 GEQ values come from the paper text, not its Table II graphic; Pyrrolidine-1 values come from the paper text (Table 1 and Table 6), 641 is (3S) by RCSB InChIKey, but the enantiomer-to-value link is unresolved; the Triclosan K_i discrepancy is unresolved.

## Superseded results (history only)

These are kept for transparency and are not current evidence:

- The v1–v3 formulas and their proxy or in-sample benchmarks (n = 30, 20, 14).
- The 25-active benchmark (Vina AUC 0.858, S AUC 0.822). Its decoy index was not verified against ZINC IDs.
- Graph-only atom-mapping RMSD values from `redock_rmsd.py`. These are wrong for symmetric and ring atoms; use `redock_rmsd_calc.py`.
- The hard 3.5 Å contact cutoff (replaced by the smooth weight).
- The five-analogue set and its hand-entered numbers (`archive/src_old/lead_optimization_engine.py`).
- The Rebek packing and v3 residence-time proxy estimates.
- The v1–v3 proxy benchmark block of the report script (`archive/v3_proxy_block.txt`).

Copies of the older scripts and reports are in `archive/`.

## Repository layout

```
.             report source (make_final_v10.py), v4 scoring and benchmark scripts,
              redocking, EEH and weight-check scripts, environment files, LICENSE,
              report PDF and structure figure (regenerated by make_final_v10.py)
data/         (not tracked) unverified literature-value draft; not used by any script
scripts/md/   MD pilot helper scripts (incomplete; no results)
archive/      superseded v1-v3 scripts, old script copies, and an old report PDF;
              not used by the report
```

Scripts read their inputs from the repository root. Large, third-party, or regenerable files are not tracked (see Third-party data).

## Quickstart

Run everything from the repository root.

**1. Environment for the report and benchmark**

```bash
conda env create -f environment.yml
conda activate tb-core
```

This file has been tested once on Linux: an environment created from it rebuilt the report and reproduced the weight-check numbers below.

Docking preparation and MD use a separate environment, which has not yet been tested in a clean setup:

```bash
conda env create -f environment-md.yml
```

AutoDock Vina 1.2.7 is not provided by either file. Install it separately and check it with `vina --version`.

**2. Rebuild the report (no docking needed)**

```bash
python make_final_v10.py
```

This writes `MTB-NL4_Computational_Screening_Summary_Report.pdf` and `mtb_nl4_2d_structure.png`.

**3. Weight-calibration check (no docking needed)**

```bash
python weights_cv.py
```

This reads the committed arrays `eps_inputs.npy` and `eps_labels.npy`. The last lines should show a train-chosen test AUC mean of 0.739 [0.583, 0.867], and a fixed (1, 1, 1.5) test AUC mean of 0.768 [0.600, 0.894].

**4. Redocking and EEH scores (need local docking files, which are not tracked)**

- `redock_rmsd_calc.py` needs local ligand and docked-pose files (`lig_*_A.pdb`, `redock_*.pdbqt`, `tcu_A.pdb`, `tcu_redock_out.pdbqt`).
- `eeh_score.py` needs `structured33/EEH_out.pdbqt`, `structured33/EEH_vina.log`, and the reference files `lig_641_docked.pdbqt` and `inha_receptor.pdbqt`. It computes the ensemble and S from existing outputs and does not run docking.
- `eps_sensitivity.py` needs the benchmark docking outputs.

To regenerate docking inputs:
- Download the structure from RCSB (for example `https://files.rcsb.org/download/4TZK.pdb`). The receptor preparation behind `inha_receptor.pdbqt` (chain A, NAD and ligand removed, hydrogens added, converted to PDBQT) is **not yet documented as a script in this repository**, so this step cannot yet be reproduced exactly.
- Embed the ligands in 3D with RDKit (from SMILES or the RCSB InChI) and convert them to PDBQT with Open Babel.
- Dock with AutoDock Vina 1.2.7 on the common receptor: center (8.79, 32.47, 60.41), box size 20 Å, exhaustiveness 32, 9 modes.
- Read the 9 mode energies with `grep -a "^   [0-9] " log`. Some logs contain binary characters, so `-a` is needed.

**5. MD pilot (not complete)**

`scripts/md/` contains helper scripts for a GROMACS pilot (AMBER99SB-ILDN protein, GAFF2/AM1-BCC ligand). The ligand topology step (acpype) has run in a pilot directory that is not tracked. The protein topology step (`pdb2gmx`) is not yet working. The helper scripts still use root-relative paths and have not been adapted to `scripts/md/`. No MD result is reported.

## Third-party data

This repository tracks code and derived inputs only. These sources are not redistributed here:

- Decoy SMILES files tracked here (`decoys_matched.smi`, `decoys_filtered.smi`, `decoys_30.smi`) are subsets of the DUD-E InhA decoy set and carry ZINC IDs, checked against the pool. The full pool `decoys_final.ism` is not tracked (SHA-256 `5945aa6509478af30c21e2df33e353cba071e0ed09776c41177c1e54d68ca82e`). The report uses only the 60 decoys in `decoys_matched.smi`. Check the DUD-E and ZINC terms before reusing these files.
- RCSB PDB structures (for example 4TZK) and UniProt P9WGR1. Obtain them from the providers; their terms apply.
- ChEMBL-derived files `new_actives.smi` and `new_actives_scores.txt` (20 compounds with ChEMBL IDs). They are not part of the current 31-active benchmark. ChEMBL data is licensed CC BY-SA 3.0 Unported (confirm at https://www.ebi.ac.uk/chembl/). The ChEMBL release used at download is not recorded in the repository. Derived files therefore carry ShareAlike; code and report text remain MIT. Cite Zdrazil B et al., Nucleic Acids Research (2024), and the ChEMBL release used.
- Table 2 literature values are cited from the papers and are not reproduced here.

## License

Code, scripts, and report text: MIT License (see `LICENSE`). This does not cover the third-party data above.

## Citation

Cite the report PDF and this repository. The reference list is in the report.
