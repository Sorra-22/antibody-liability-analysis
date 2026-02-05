# README.md
# Antibody Sequence & Structure Liability Analysis

**Tech:** Python, Biopython, AlphaFold2, PyMOL  
**Focus:** developability / aggregation risk signals using sequence + structure context.

## What This Project Does

1. **Sequence liability analysis**
   - Loads antibody variable-region sequences from `antibodies.fasta`
   - Extracts approximate **CDR1/CDR2/CDR3** windows (fast MVP approach)
   - Computes developability-relevant metrics:
     - Net charge (K+R − D−E)
     - Hydrophobic residue fraction
     - CDR-specific charge/hydrophobicity

2. **Structure-guided interpretation**
   - Uses **AlphaFold2** to predict 3D structure (stored in `structure/ranked_0.pdb`)
   - Uses **PyMOL** to visualize CDRs and assess spatial clustering of charged/hydrophobic residues

---

## Repo Structure

antibody-liability-analysis/
│── sequence_analysis.py
│── antibodies.fasta
│── structure/
│ ├── ranked_0.pdb
│ ├── pymol_session.pse
│── figures/
│ └── antibody_structure.png
│── README.md

