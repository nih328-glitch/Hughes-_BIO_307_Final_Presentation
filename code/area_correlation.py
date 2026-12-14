"""Buried-surface-area check (Xu et al. 1997: number of interface H-bonds grows with buried area, r = 0.89).
For every interface in outputs/my_results_live.csv:
    buried area = SASA(chain A alone) + SASA(chain B alone) - SASA(complex)      (heavy atoms, 1.4 A probe)
Reports:
  1. my buried area vs the paper's Table II buried ASA (54 interfaces): Pearson r and mean ratio
  2. correlation between interface H-bonds and buried area: my H-bond counts vs my area (all interfaces),
     and the paper's H-bonds vs the paper's area (Table II) for comparison with the paper's r = 0.89
Writes outputs/area_results.csv and outputs/area_summary.txt.   Usage: python code/area_correlation.py
"""
import csv, os, sys, tempfile, contextlib, io
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE)
from Bio.PDB import PDBParser
from Bio.PDB.SASA import ShrakeRupley
from preprocess_pdb import preprocess

def buried_area(clean_pdb, ids_a, ids_b):
    s = PDBParser(QUIET=True).get_structure("x", clean_pdb)
    sr = ShrakeRupley(probe_radius=1.4, n_points=200)
    sr.compute(s[0], level="A")
    def in_complex(chains):
        return sum(a.sasa for ch in s[0] if ch.id in chains for a in ch.get_atoms())
    def alone(chains):
        sub = PDBParser(QUIET=True).get_structure("y", clean_pdb)
        for ch in list(sub[0]):
            if ch.id not in chains: sub[0].detach_child(ch.id)
        sr.compute(sub[0], level="A")
        return sum(a.sasa for a in sub[0].get_atoms())
    A, B = set(ids_a), set(ids_b)
    return (alone(A) - in_complex(A)) + (alone(B) - in_complex(B))

def pearson(x, y):
    return float(np.corrcoef(x, y)[0, 1]) if len(x) > 2 else float("nan")

def main():
    live = list(csv.DictReader(open(os.path.join(ROOT, "outputs", "my_results_live.csv"))))
    ov = {}
    p = os.path.join(ROOT, "data", "chain_overrides.csv")
    if os.path.exists(p):
        ov = {(o["pdb"], o["chain_a"], o["chain_b"]): (o["use_a"], o["use_b"]) for o in csv.DictReader(open(p))}
    t2 = {(r["pdb"], r["chain_a"], r["chain_b"]): r for r in csv.DictReader(open(os.path.join(ROOT, "data", "paper_table2_high_res.csv")))}
    tmp = tempfile.mkdtemp(); rows = []; bad = []
    for k, r in enumerate(live, 1):
        key = (r["pdb"], r["chain_a"], r["chain_b"]); ua, ub = ov.get(key, (key[1], key[2]))
        try:
            clean = os.path.join(tmp, "c.pdb")
            with contextlib.redirect_stdout(io.StringIO()):
                preprocess(os.path.join(ROOT, "data", "pdb", key[0] + ".pdb"), ua, ub, clean)
            area = buried_area(clean, [c for c in ua.split(",") if c], [c for c in ub.split(",") if c])
            rows.append([*key, int(r["my_hb"]), round(area, 1), t2[key]["buried_asa"] if key in t2 else "", t2[key]["paper_hb"] if key in t2 else ""])
            print(f"[{k}/{len(live)}] {key[0]}:{key[1]}{key[2]} area={area:.0f}")
        except Exception as e:
            bad.append((key, str(e)[:100])); print(f"[{k}/{len(live)}] {key} FAILED {e}")
    out = os.path.join(ROOT, "outputs")
    with open(os.path.join(out, "area_results.csv"), "w", newline="") as f:
        w = csv.writer(f); w.writerow(["pdb", "chain_a", "chain_b", "my_hb", "my_buried_area", "paper_buried_asa", "paper_hb"]); w.writerows(rows)
    hb = np.array([r[3] for r in rows], float); ar = np.array([r[4] for r in rows], float)
    t = [r for r in rows if r[5] != ""]
    mine_t = np.array([r[4] for r in t], float); pap_t = np.array([float(r[5]) for r in t])
    lines = [f"Interfaces with an area: {len(rows)} (failed: {len(bad)})",
             f"[All] my H-bonds vs my buried area: r = {pearson(hb, ar):.3f}  (paper: r = 0.89)",
             f"[Table II, n={len(t)}] my H-bonds vs my buried area: r = {pearson([r[3] for r in t], mine_t):.3f}",
             f"[Table II, n={len(t)}] paper H-bonds vs paper buried area: r = {pearson([float(r[6]) for r in t], pap_t):.3f}",
             ]
    if len(t):
        lines.append(f"[Table II, n={len(t)}] my area vs paper area: r = {pearson(mine_t, pap_t):.3f}; mean mine {mine_t.mean():.0f} vs paper {pap_t.mean():.0f} A^2 (ratio {mine_t.mean()/pap_t.mean():.2f})")
    open(os.path.join(out, "area_summary.txt"), "w").write("\n".join(lines) + "\n"); print("\n".join(lines))

if __name__ == "__main__":
    main()
