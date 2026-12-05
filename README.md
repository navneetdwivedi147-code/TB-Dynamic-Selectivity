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

**Redocking control** (each structure docked into its own receptor; RDKit CalcRMS on heavy atoms, bond orders from the SMILES template, no alignment):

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

**Reference compounds (report Table 2)**: PT70 values come from the full text of Luckner et al. 2010 (K₁ = 22 pM; residence time 24 min; IC₅₀ = 5.3 nM at 10 nM InhA and 50.3 nM at 100 nM InhA; Kᵢ^app = 7.8 nM). Values for the other reference compounds are still pending full-text verification.

## Known limitations
- Static docking poses only. The 9-pose Boltzmann ensemble is not an MD ensemble.
- Pose reproduction fails for 4 of 7 verified ligands (5–9 Å).
- The v4.0 score is not shown to beat static Vina; the AUC difference is within noise.
- Weights are fixed heuristics, and their calibration did not generalize within the benchmark.
- Burial-term normalization inconsistency (see above).
- The benchmark is small (31 actives). Decoys are property-matched, not experimentally confirmed inactives.
- Human off-target selectivity has not been computed.
- No MD production run has been performed. The MD pilot in `scripts/md/` is incomplete, and no MD result is reported.
- Table 2 values for five reference compounds (NITD-916, GSK693, GEQ, Pyrrolidine-1, Triclosan) are still pending full-text verification.

## Superseded results (history only)

These are kept for transparency and are not current evidence:
- The v1–v3 formulas and their proxy or in-sample benchmarks (n = 30, 20, 14).
- The 25-active benchmark (Vina AUC 0.858, S AUC 0.822). Its decoy index was not verified against ZINC IDs.
- Graph-only atom-mapping RMSD values from `redock_rmsd.py`. These are wrong for symmetric and ring atoms; use `redock_rmsd_calc.py`.
- The hard 3.5 Å contact cutoff (replaced by the smooth weight).
- The five-analogue set and its hand-entered numbers in `lead_optimization_engine.py`.
- The Rebek packing and v3 residence-time proxy estimates.

Copies of the older scripts are in `archive/`.

## Repository layout

```
.              report source (make_final_v10.py), v4 scoring (v4_ensemble.py),
               benchmark, redocking, EEH and weight-check scripts, report PDF
data/          benchmark inputs and score tables
results/       figure and report copies
scripts/md/    MD pilot helper scripts (incomplete; no results)
archive/       superseded v1–v3 scripts and copies (not used by the report)
```

## Quickstart

Run everything from the repository root.

**1. Environment**

```bash
conda env create -f environment.yml
conda activate tb-core
```

`environment.yml` creates `tb-core` (report, benchmark, and weight-check scripts; no docking or MD tools). Docking preparation and MD need `environment-md.yml` (`tb-md`). AutoDock Vina 1.2.7 is not provided by either file and must be installed separately; check with `vina --version`.

**2. Rebuild the report from committed inputs (no docking needed)**

```bash
python make_final_v10.py
```

This writes `MTB-NL4_Computational_Screening_Summary_Report.pdf`.

**3. Recompute the weight-calibration check (no docking needed)**

```bash
python weights_cv.py
```

This reads the committed input arrays `eps_inputs.npy` and `eps_labels.npy`.

**4. Docking and scoring (needs inputs that are not committed)**

`.gitignore` excludes PDB files, PDBQT files, SDF files, logs, and Vina outputs. To regenerate them:
- Download the structure from RCSB (for example `https://files.rcsb.org/download/4TZK.pdb`). The receptor preparation behind `inha_receptor.pdbqt` (chain A, NAD and ligand removed, hydrogens added, converted to PDBQT) is **not yet documented as a script in this repository**, so this step cannot yet be reproduced exactly.
- Build ligands from SMILES or the RCSB InChI with RDKit (ETKDG and MMFF), then convert them to PDBQT.
- Dock with AutoDock Vina 1.2.7 on the common receptor: center (8.79, 32.47, 60.41), box size 20 Å, exhaustiveness 32, 9 modes.
- Read the 9 mode energies from each log with `grep -a "^   [0-9] " log`. Some logs contain binary characters, so `-a` is needed.
- `eeh_score.py` reads existing EEH docking outputs in `structured33/` and computes the ensemble and S. It does not run docking.

**5. MD pilot (not complete)**

`scripts/md/` contains helper scripts for a GROMACS pilot (AMBER99SB-ILDN protein, GAFF2/AM1-BCC ligand). The ligand topology step runs. The protein topology step is not yet working. No MD result is reported.

## License

No license file yet. A LICENSE file (MIT or Apache-2.0) is pending, so default copyright applies until one is added.

## Citation

Cite the report PDF and this repository. The reference list is in the report.
