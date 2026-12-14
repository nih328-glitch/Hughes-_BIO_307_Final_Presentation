"""Show what each chain in a PDB file actually contains.

Usage:
    python code/show_chains.py                  (checks the default list below)
    python code/show_chains.py data/pdb/7ins.pdb [more files...]
"""
import os
import sys
from collections import Counter

from Bio.PDB import PDBParser
from Bio.PDB.Polypeptide import is_aa

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
DEFAULT = ["1aab", "1hjj", "7ins", "1sps"]
HEADER_TAGS = ("HEADER", "OBSLTE", "SPRSDE", "EXPDTA", "REVDAT   1 ")


def show(path):
    print("=" * 70)
    print(path)
    with open(path) as f:
        lines = f.readlines()
    for line in lines:
        if line.startswith(HEADER_TAGS) or line.startswith("REMARK   2 RESOLUTION"):
            print("  " + line.rstrip())
        # REMARK 350 says which chains make up the biological assembly
        if line.startswith("REMARK 350") and "CHAINS:" in line:
            print("  " + line.rstrip())
    structure = PDBParser(QUIET=True).get_structure("x", path)
    models = list(structure)
    print(f"  {len(models)} model(s)")
    for model in models[:3]:
        for chain in model:
            residues = list(chain)
            amino = [r for r in residues if is_aa(r, standard=True)]
            full = [r for r in amino if all(a in r for a in ("N", "CA", "C"))]
            names = Counter(r.get_resname() for r in residues)
            atoms = sum(len(r) for r in residues)
            print(f"  model {model.id} chain {chain.id!r}: {len(residues)} residues, "
                  f"{atoms} atoms, {len(amino)} standard amino acids "
                  f"({len(full)} with full backbone)")
            print("      " + ", ".join(f"{n} x{c}" for n, c in names.most_common(8)))
    if len(models) > 3:
        print(f"  ... {len(models) - 3} more models not shown")


if __name__ == "__main__":
    paths = sys.argv[1:] or [os.path.join(ROOT, "data", "pdb", p + ".pdb") for p in DEFAULT]
    for p in paths:
        if os.path.exists(p):
            show(p)
        else:
            print(f"not found: {p}")
