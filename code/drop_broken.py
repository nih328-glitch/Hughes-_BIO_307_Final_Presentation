import sys
from collections import OrderedDict

BACKBONE = {"N", "CA", "C"}

def drop_incomplete_residues(lines):
    """Remove ATOM/HETATM residues missing any of N, CA, C."""
    residues = OrderedDict()
    for line in lines:
        if line.startswith(("ATOM", "HETATM")):
            key = (line[21], line[22:26], line[26])  # chain, resSeq, iCode
            residues.setdefault(key, set()).add(line[12:16].strip())
    bad = {k for k, names in residues.items() if not BACKBONE <= names}
    kept = [
        l for l in lines
        if not (l.startswith(("ATOM", "HETATM", "ANISOU"))
                and (l[21], l[22:26], l[26]) in bad)
    ]
    return kept, sorted(bad)

if __name__ == "__main__":
    src, dst = sys.argv[1], sys.argv[2]
    with open(src) as f:
        kept, bad = drop_incomplete_residues(f.readlines())
    with open(dst, "w") as f:
        f.writelines(kept)
    for chain, num, icode in bad:
        print(f"  dropped chain {chain} residue {num.strip()}{icode.strip()} (missing backbone)")
