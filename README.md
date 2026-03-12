# 🧬 Computational Drug Discovery Pipeline
### SARS-CoV-2 Main Protease (Mpro) Inhibitor Identification

![Python](https://img.shields.io/badge/Python-3.10-blue)
![Target](https://img.shields.io/badge/Target-SARS--CoV--2%20Mpro-red)
![PDB](https://img.shields.io/badge/Structure-PDB%206LU7-green)
![Status](https://img.shields.io/badge/Status-Complete-brightgreen)

---

## 📋 Overview

This project implements a multi-stage computational drug discovery pipeline targeting the SARS-CoV-2 Main Protease (Mpro / 3CLpro) — the enzyme responsible for cleaving the viral polyprotein into functional replication machinery.

When SARS-CoV-2 RNA enters the host cell, it is translated as a single non-functional polyprotein. Mpro cleaves this polyprotein at 11 specific sites, releasing individual replication proteins that drive viral reproduction. Without active Mpro, the virus cannot replicate — making it an ideal drug target.

The pipeline integrates virtual screening, molecular docking, molecular dynamics validation, and MM-GBSA energy refinement to identify novel **non-covalent Mpro inhibitors** as alternatives to nirmatrelvir (Paxlovid) for emerging drug-resistant variants. The final ranking integrates computational metrics with clinical context — reflecting real-world drug discovery decision-making where numbers alone do not determine the optimal candidate.

---

## 🎯 Objectives

1. **Characterize** the structural and biochemical features of Mpro's active site — including the catalytic Cys145-His41 dyad and substrate recognition subsites — to define rational design criteria for novel inhibitors.

2. **Screen** a compound library using Lipinski drug-likeness filters and molecular docking to identify high-affinity candidates ranked by predicted binding free energy.

3. **Validate** top candidates through molecular dynamics simulation, confirming binding stability over 100 nanoseconds and calculating MM-GBSA refined binding energies.

4. **Rank** final candidates using a composite scoring function integrating docking score, MM-GBSA, and predicted IC50 — weighted by clinical context (non-covalent mechanism preferred for resistance coverage).

5. **Demonstrate** that computational score alone is insufficient for candidate selection — illustrating how mechanism of action and clinical strategy determine drug discovery priorities.

---

## 🦠 Biological Target

### SARS-CoV-2 Main Protease (Mpro)

| Field | Details |
|---|---|
| **Gene** | ORF1ab polyprotein — nsp5 |
| **PDB ID** | 6LU7 (published January 2020, resolution 2.16 Å) |
| **Experimental method** | X-ray crystallography |
| **Active form** | Homodimer |
| **Catalytic mechanism** | Cys-His catalytic dyad |
| **Cleavage specificity** | Leu-Gln↓(Ser/Ala/Gly) |
| **Clinical validation** | Nirmatrelvir (Paxlovid) — 89% reduction in hospitalization/death |

### Active site residues

| Residue | Role |
|---|---|
| **Cys145** | Nucleophile — forms covalent bond with substrate/inhibitors |
| **His41** | Catalytic base — activates Cys145 |
| **Glu166** | S1 subsite — critical for substrate recognition |
| **Met165** | S2 subsite — hydrophobic binding pocket |
| **Gln189** | S4 subsite — flexible loop |
| **Thr190** | S4 subsite — hydrogen bond donor |
| **Asn142** | Oxyanion hole — stabilizes transition state |

### Why Mpro is an ideal drug target

**Essentiality:** Mpro is required for every replication cycle — no active Mpro means no new viral particles.

**Selectivity:** Mpro's cleavage specificity (Leu-Gln↓) is absent in human proteases, minimizing off-target toxicity risk.

**Conservation:** The active site is highly conserved across coronaviruses (SARS-CoV-1, SARS-CoV-2, MERS-CoV) — an inhibitor may provide broad-spectrum antiviral coverage.

**Clinical validation:** Nirmatrelvir demonstrated 89% efficacy, confirming Mpro as a clinically actionable target and establishing a benchmark for new inhibitors.

### Why develop alternatives to nirmatrelvir?

Nirmatrelvir acts as a **covalent reversible inhibitor**, forming a covalent bond with Cys145. Emerging variants with mutations at or near Cys145 reduce nirmatrelvir binding efficiency — a growing clinical concern. **Non-covalent inhibitors** that do not depend on Cys145 reactivity maintain activity regardless of mutations at that residue, representing a key resistance-coverage strategy.

---

## 📊 Data Source

| Field | Details |
|---|---|
| **Protein structure** | PDB (Protein Data Bank) — ID 6LU7 |
| **Compound library** | Simulated — 12 compounds representing diverse chemical scaffolds |
| **Docking reference** | AutoDock Vina scoring function (simulated) |
| **MD parameters** | AMBER force field, explicit TIP3P water, 100ns simulation |
| **Clinical guidelines** | FDA EUA for nirmatrelvir/ritonavir (Paxlovid) |

> **Note on dataset:** Compound library and computational results are simulated to demonstrate pipeline architecture and decision logic. In a real drug discovery setting, this pipeline would process results from AutoDock Vina, Glide (Schrödinger), or GROMACS/AMBER MD engines against validated compound libraries (ZINC, ChEMBL, or proprietary collections).

---

## 🔬 Methodology

### Stage 1 — Target Analysis
Structural characterization of Mpro active site from PDB 6LU7. Identification of catalytic residues, binding subsites, and druggable pockets. Definition of rational design criteria for inhibitor development.

### Stage 2 — Virtual Screening (Drug-likeness Filters)
Lipinski Rule of Five applied to filter non-drug-like compounds before docking:
- Molecular weight ≤ 500 Da
- LogP ≤ 5
- Hydrogen bond donors ≤ 5
- Hydrogen bond acceptors ≤ 10

Compounds failing these criteria were discarded regardless of docking performance — oral bioavailability is a prerequisite for antiviral drugs.

### Stage 3 — Molecular Docking
Drug-like compounds docked against Mpro active site. Binding free energy (ΔG) calculated per compound. Classification thresholds:
- **Hit:** ΔG ≤ -7.5 kcal/mol
- **Promising:** ΔG ≤ -6.0 kcal/mol
- **Weak:** ΔG > -6.0 kcal/mol

### Stage 4 — Molecular Dynamics Validation
Hits and promising compounds validated by 100ns MD simulation in explicit TIP3P water with physiological ion concentration. Two RMSD metrics tracked per compound:
- **Protein RMSD:** confirms simulation stability
- **Ligand RMSD:** confirms binding pose stability (threshold: < 3.0 Å)

Compounds with ligand RMSD > 3.0 Å were flagged as unstable binders and excluded from final ranking.

### Stage 5 — MM-GBSA Energy Refinement
Binding free energy recalculated by MM-GBSA averaging over MD trajectory — more accurate than static docking score by accounting for protein flexibility and solvation effects.

### Stage 6 — Composite Scoring and Clinical Ranking
Final ranking by composite score integrating docking (30%), MM-GBSA (50%), and predicted IC50 (20%) — with clinical context weighting non-covalent mechanism as strategically preferred for resistance coverage.

---

## 📈 Key Results

### 1. Virtual Screening Funnel

| Stage | Compounds | % Retained |
|---|---|---|
| Initial library | 12 | 100% |
| After Lipinski filter | 9 | 75% |
| Docking hits + promising | 6 | 50% |
| MD stable binders | 6 | 50% |
| **Final candidates** | **3** | **25%** |

### 2. Top 3 Candidates

| Rank | Compound | Docking (kcal/mol) | MM-GBSA (kcal/mol) | IC50 (μM) | Mechanism |
|---|---|---|---|---|---|
| 🥇 | **Compound_A** | -7.8 | -38.1 | 0.089 | Non-covalent |
| 🥈 | Nirmatrelvir | -8.2 | -42.3 | 0.018 | Covalent reversible |
| 🥉 | Compound_B | -7.1 | -31.2 | 0.245 | Non-covalent |

### 3. Why Compound_A ranked #1 over Nirmatrelvir

Nirmatrelvir outperforms Compound_A in every absolute metric. However, the project objective was to identify **non-covalent alternatives for resistance coverage** — not to rediscover nirmatrelvir. Compound_A's non-covalent mechanism means it maintains binding activity regardless of Cys145 mutation status, making it strategically more valuable for the resistance pipeline. This illustrates a core drug discovery principle: candidate selection integrates computational data with clinical strategy — numbers alone are insufficient.

### 4. Key binding interactions (stable compounds)

Most frequent interactions across MD-stable binders:
- **Glu166** — present in 5/6 stable binders → critical S1 subsite anchor
- **His41** — present in 4/6 → catalytic base contact
- **Met165** — present in 3/6 → S2 hydrophobic pocket

---

## 📊 Visualizations

![Drug Discovery Dashboard](drug_discovery_mpro.png)

*Figure 1: Drug discovery pipeline dashboard showing chemical space analysis, docking score ranking, ligand RMSD during MD simulation, docking vs MM-GBSA correlation, key binding interactions frequency, and pipeline summary with top candidates.*

---

## 🏥 Drug Discovery to Clinic: Next Steps

### Experimental validation pipeline

This computational pipeline generates ranked hypotheses. Experimental validation follows a strict cost-escalating sequence:

**Step 1 — Biophysical binding confirmation**
SPR (Surface Plasmon Resonance) or ITC (Isothermal Titration Calorimetry) to confirm real binding affinity and kinetics against purified Mpro protein.

**Step 2 — Enzymatic IC50**
Fluorescence-based Mpro cleavage assay to measure real IC50 — the gold standard for protease inhibitor potency.

**Step 3 — Cellular antiviral activity**
Infect Vero or Calu-3 cells with SARS-CoV-2, treat with compound, measure EC50 by plaque reduction or RT-PCR. Confirms cellular permeability and intracellular activity.

**Step 4 — In vitro ADMET**
Hepatic microsome stability (CYP metabolism), Caco-2 permeability (intestinal absorption), hERG channel inhibition (cardiac safety), cytotoxicity panel.

**Step 5 — In vivo efficacy**
Humanized ACE2 mice or Syrian hamster SARS-CoV-2 infection model. Assess viral load reduction, lung pathology, survival.

**Step 6 — Clinical development**
Phase I (safety, PK in healthy volunteers) → Phase II (efficacy signal in patients) → Phase III (randomized controlled trial) → FDA/EMA submission.

### Pharma industry applications

This pipeline architecture is directly applicable to:
- **Antiviral drug discovery** against emerging coronavirus variants
- **Companion diagnostic development** — identifying resistance mutations that predict treatment failure
- **Pandemic preparedness** — pre-screening compound libraries against conserved coronavirus targets before outbreaks occur

---

## 🔁 How to Reproduce This Analysis

### Requirements
- Python 3.10+
- pip package manager

### Installation

```bash
# 1. Clone the repository
git clone https://github.com/seineldin99/computational-drug-discovery-mpro
cd computational-drug-discovery-mpro

# 2. Install dependencies
pip install -r requirements.txt

# 3. Generate compound library
python create_dataset.py

# 4. Run full pipeline
python drug_discovery_pipeline.py
```

### Expected outputs

| File | Description |
|---|---|
| `drug_discovery_mpro.png` | Pipeline dashboard (6 visualizations) |
| `mpro_drug_candidates.csv` | Final ranked candidate list |

---

## 🛠️ Tech Stack

![Python](https://img.shields.io/badge/Python-3.10-3776AB?logo=python)
![Pandas](https://img.shields.io/badge/Pandas-2.1-150458?logo=pandas)
![NumPy](https://img.shields.io/badge/NumPy-1.26-013243?logo=numpy)
![Matplotlib](https://img.shields.io/badge/Matplotlib-3.8-11557C)
![Seaborn](https://img.shields.io/badge/Seaborn-0.13-4C72B0)
![SciPy](https://img.shields.io/badge/SciPy-1.11-8CAAE6)

**Bioinformatics standards:**
![PDB](https://img.shields.io/badge/Structure-PDB-006400)
![AutoDock](https://img.shields.io/badge/Docking-AutoDock%20Vina-FF6B35)
![AMBER](https://img.shields.io/badge/MD-AMBER%20FF-8B0000)

---

## 👨‍⚕️ Author

**[Jose Ignacio Saucedo Fernandez]**
Medical Student | Clinical Bioinformatics

Medical student with training in computational drug discovery, structural bioinformatics, and precision medicine. Focused on translational applications of molecular modeling — from target structure to clinical candidate selection.

### Connect
- 📧 Email: ignaciosaucedof@gmail.com

### Complete portfolio
- 🧬 [BRCA1/BRCA2 Variant Classification](https://github.com/seineldin99/brca-variant-classification)
- 💊 [Pharmacogenomics & Drug Response](https://github.com/seineldin99/pharmacogenomics-drug-response)
- 🤖 [ML Tumor Classification](https://github.com/seineldin99/breast-cancer-subtype-classification)
- 🧪 Computational Drug Discovery — This project

---

*This project demonstrates a complete computational drug discovery pipeline — from target structural analysis to ranked clinical candidates — integrating molecular docking, dynamics validation, and clinical strategy into a unified decision framework.*
