# sequence_analysis.py
"""
Antibody Sequence Liability Analysis (MVP)
- Reads antibody variable-region sequences from antibodies.fasta
- Extracts approximate CDR regions by positional slicing (IMGT-like *approximation*)
- Computes charge + hydrophobicity metrics overall and per-region
- Writes a TSV summary + a simple figure

Notes
-----
This is intentionally lightweight and reproducible.
If you want *numbering-accurate* CDR extraction (IMGT/Kabat/Chothia),
we can extend this to use ANARCI (recommended in industry).
"""

from __future__ import annotations

import os
import sys
from dataclasses import dataclass
from typing import Dict, List, Tuple

from Bio import SeqIO
import matplotlib.pyplot as plt


# -----------------------------
# Config: approximate CDR ranges
# -----------------------------
# Positions are 1-based (inclusive) and refer to the input sequence.
# For a quick MVP, we use common IMGT-like windows that often align reasonably for many V-domains.
# If your sequences are not trimmed to the variable domain, results will be unreliable.
CDR_RANGES_1BASED: Dict[str, List[Tuple[str, int, int]]] = {
    "CDR1": [("CDR1", 27, 38)],
    "CDR2": [("CDR2", 56, 65)],
    "CDR3": [("CDR3", 105, 117)],
}

FRAMEWORK_RANGES_1BASED: List[Tuple[str, int, int]] = [
    ("FR1", 1, 26),
    ("FR2", 39, 55),
    ("FR3", 66, 104),
    ("FR4", 118, 128),  # many V-domains end around here; will clamp to sequence length
]

CHARGED_POS = set("KR")
CHARGED_NEG = set("DE")
HYDROPHOBIC = set("AILMFWVY")  # common developability hydrophobics


# -----------------------------
# Helpers
# -----------------------------
def sanitize_aa_sequence(seq: str) -> str:
    seq = seq.strip().upper().replace(" ", "").replace("\n", "")
    # Keep common AA letters; remove gaps/dots
    seq = seq.replace("-", "").replace(".", "")
    return seq


def slice_1based(seq: str, start: int, end: int) -> str:
    """Safely slice seq using 1-based inclusive coordinates, clamping to bounds."""
    if start < 1:
        start = 1
    if end < 1:
        return ""
    n = len(seq)
    if start > n:
        return ""
    if end > n:
        end = n
    # Convert to 0-based python slicing; end inclusive -> end index is 'end'
    return seq[start - 1 : end]


def compute_net_charge(seq: str) -> int:
    seq = sanitize_aa_sequence(seq)
    return sum(aa in CHARGED_POS for aa in seq) - sum(aa in CHARGED_NEG for aa in seq)


def compute_hydrophobic_fraction(seq: str) -> float:
    seq = sanitize_aa_sequence(seq)
    if not seq:
        return 0.0
    return sum(aa in HYDROPHOBIC for aa in seq) / len(seq)


def compute_basic_counts(seq: str) -> Dict[str, int]:
    seq = sanitize_aa_sequence(seq)
    return {
        "len": len(seq),
        "pos": sum(aa in CHARGED_POS for aa in seq),
        "neg": sum(aa in CHARGED_NEG for aa in seq),
        "hyd": sum(aa in HYDROPHOBIC for aa in seq),
    }


@dataclass
class RegionMetrics:
    length: int
    net_charge: int
    hydrophobic_fraction: float


def region_metrics(seq: str) -> RegionMetrics:
    counts = compute_basic_counts(seq)
    length = counts["len"]
    net = counts["pos"] - counts["neg"]
    hyd_frac = (counts["hyd"] / length) if length else 0.0
    return RegionMetrics(length=length, net_charge=net, hydrophobic_fraction=hyd_frac)


def extract_regions(seq: str) -> Dict[str, str]:
    """
    Returns dict of region_name -> region_sequence
    Includes CDR1/2/3 and FR1/2/3/4 (as available).
    """
    seq = sanitize_aa_sequence(seq)
    regions: Dict[str, str] = {}

    # Framework regions
    for name, s, e in FRAMEWORK_RANGES_1BASED:
        regions[name] = slice_1based(seq, s, e)

    # CDR regions
    for key, spans in CDR_RANGES_1BASED.items():
        # key is "CDR1/2/3"; spans list contains ("CDR1", start, end)
        for name, s, e in spans:
            regions[name] = slice_1based(seq, s, e)

    return regions


def ensure_dirs():
    os.makedirs("figures", exist_ok=True)
    os.makedirs("structure", exist_ok=True)


def write_tsv(path: str, header: List[str], rows: List[List[str]]) -> None:
    with open(path, "w", encoding="utf-8") as f:
        f.write("\t".join(header) + "\n")
        for r in rows:
            f.write("\t".join(map(str, r)) + "\n")


# -----------------------------
# Main
# -----------------------------
def main(fasta_path: str = "antibodies.fasta") -> int:
    ensure_dirs()

    if not os.path.exists(fasta_path):
        print(f"[ERROR] FASTA not found: {fasta_path}", file=sys.stderr)
        return 1

    records = list(SeqIO.parse(fasta_path, "fasta"))
    if not records:
        print("[ERROR] No sequences found in FASTA.", file=sys.stderr)
        return 1

    summary_rows: List[List[str]] = []
    charges_for_plot: List[int] = []
    ids_for_plot: List[str] = []

    # Output header
    header = [
        "id",
        "length",
        "net_charge",
        "hydrophobic_fraction",
        "CDR1_len",
        "CDR1_charge",
        "CDR1_hydro_frac",
        "CDR2_len",
        "CDR2_charge",
        "CDR2_hydro_frac",
        "CDR3_len",
        "CDR3_charge",
        "CDR3_hydro_frac",
    ]

    for rec in records:
        seq = sanitize_aa_sequence(str(rec.seq))
        if len(seq) < 110:
            # Many variable domains are ~110–130 aa. If shorter, warn but still compute.
            print(f"[WARN] {rec.id}: sequence length {len(seq)} looks short for a V-domain. Results may be unreliable.")

        overall = region_metrics(seq)
        regions = extract_regions(seq)

        cdr1 = region_metrics(regions.get("CDR1", ""))
        cdr2 = region_metrics(regions.get("CDR2", ""))
        cdr3 = region_metrics(regions.get("CDR3", ""))

        summary_rows.append(
            [
                rec.id,
                overall.length,
                overall.net_charge,
                f"{overall.hydrophobic_fraction:.3f}",
                cdr1.length,
                cdr1.net_charge,
                f"{cdr1.hydrophobic_fraction:.3f}",
                cdr2.length,
                cdr2.net_charge,
                f"{cdr2.hydrophobic_fraction:.3f}",
                cdr3.length,
                cdr3.net_charge,
                f"{cdr3.hydrophobic_fraction:.3f}",
            ]
        )

        charges_for_plot.append(overall.net_charge)
        ids_for_plot.append(rec.id)

    out_tsv = os.path.join("figures", "liability_summary.tsv")
    write_tsv(out_tsv, header, summary_rows)
    print(f"[OK] Wrote summary: {out_tsv}")

    # Simple plot: net charge per sequence
    plt.figure()
    plt.bar(range(len(ids_for_plot)), charges_for_plot)
    plt.xticks(range(len(ids_for_plot)), ids_for_plot, rotation=45, ha="right")
    plt.ylabel("Net charge (K+R - D-E)")
    plt.title("Antibody Net Charge (Sequence-level)")
    plt.tight_layout()
    fig_path = os.path.join("figures", "net_charge.png")
    plt.savefig(fig_path, dpi=200)
    plt.close()
    print(f"[OK] Saved figure: {fig_path}")

    # Optional: print quick “flag” signals for triage
    print("\nQuick triage flags (heuristic):")
    for row in summary_rows:
        _id = row[0]
        net_charge = int(row[2])
        hydro_frac = float(row[3])
        cdr3_charge = int(row[10])
        cdr3_hydro = float(row[11])

        flags = []
        if abs(net_charge) >= 8:
            flags.append("HIGH_ABS_CHARGE")
        if hydro_frac >= 0.38:
            flags.append("HIGH_HYDROPHOBICITY")
        if abs(cdr3_charge) >= 4:
            flags.append("CDR3_CHARGE_PATCH_RISK")
        if cdr3_hydro >= 0.45:
            flags.append("CDR3_HYDRO_PATCH_RISK")

        if flags:
            print(f"  - {_id}: {', '.join(flags)}")

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
