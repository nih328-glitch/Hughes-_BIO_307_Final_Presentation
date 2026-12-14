"""Recreates Xu et al. 1997 Table III (O-O, N-N, O-N hydrogen bonds) and Table IV (main chain-main chain,
main chain-side chain, side chain-side chain) from my own detector.
Re-runs the same pipeline as run_interfaces.py (clean -> PDB2PQR hydrogens -> detector) for every interface in
outputs/my_results_live.csv, so it takes about as long as that run (~15-25 min).
Usage : python code/composition.py          (or:  python code/composition.py --summary-only  to redo the tables
                                              from outputs/composition_per_interface.csv without rerunning)
Output: outputs/composition_per_interface.csv, outputs/composition_summary.txt
Not reproduced: the paper's "expected percentage" rows (Eq. 4), because the paper's text does not say exactly
which atoms count as potential partners.
"""
import csv, os, sys, tempfile, contextlib, io
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE)
MAIN = {"N", "O", "OXT", "CA", "C"}
PAPER3 = {"O-O": (1.63, 2.58, 15.2), "N-N": (0.08, 0.40, 0.7), "O-N": (8.93, 10.43, 83.5)}
PAPER4 = {"main-main": (2.42, 4.94, 22.6), "main-side": (3.78, 4.97, 35.4), "side-side": (4.20, 5.35, 39.3)}

def classify(donor_name, donor_elem, acc_name, acc_elem):
    """Return (Table III type or None, Table IV type). Sulfur-containing bonds belong to neither Table III type."""
    e = sorted([donor_elem.strip().upper(), acc_elem.strip().upper()])
    t3 = {("O", "O"): "O-O", ("N", "N"): "N-N", ("N", "O"): "O-N"}.get(tuple(e))
    m = (donor_name.strip() in MAIN) + (acc_name.strip() in MAIN)
    t4 = {2: "main-main", 1: "main-side", 0: "side-side"}[m]
    return t3, t4

def tally(details):
    c = dict.fromkeys(["O-O", "N-N", "O-N", "main-main", "main-side", "side-side"], 0)
    for d in details:
        donor, acc = d[0], d[2]
        t3, t4 = classify(donor.get_name(), donor.element, acc.get_name(), acc.element)
        if t3: c[t3] += 1
        c[t4] += 1
    return c

def summarize(rows):
    out = []
    n_all = np.array([int(r["total"]) for r in rows], float)
    for title, keys, paper in (("Table III. Composition of hydrogen bonds per interface", ["O-O", "N-N", "O-N"], PAPER3),
                               ("Table IV. Interfacial hydrogen bonds by main chain / side chain", ["main-main", "main-side", "side-side"], PAPER4)):
        out.append(title + f"  (mine: {len(rows)} interfaces, {int(n_all.sum())} H-bonds)")
        out.append(f"{'':12s}{'mean mine':>10s}{'mean paper':>11s}{'SD mine':>9s}{'SD paper':>9s}{'% mine':>8s}{'% paper':>8s}")
        for k in keys:
            v = np.array([int(r[k]) for r in rows], float)
            out.append(f"{k:12s}{v.mean():10.2f}{paper[k][0]:11.2f}{v.std(ddof=1):9.2f}{paper[k][1]:9.2f}{100*v.sum()/n_all.sum():8.1f}{paper[k][2]:8.1f}")
        out.append("")
    return "\n".join(out)

def main(summary_only=False):
    out = os.path.join(ROOT, "outputs")
    per = os.path.join(out, "composition_per_interface.csv")
    cols = ["pdb", "chain_a", "chain_b", "total", "O-O", "N-N", "O-N", "main-main", "main-side", "side-side"]
    if not summary_only:
        from preprocess_pdb import preprocess
        from hbond_detector import analyze_interface
        from run_interfaces import add_hydrogens
        live = list(csv.DictReader(open(os.path.join(out, "my_results_live.csv"))))
        ov = {}
        p = os.path.join(ROOT, "data", "chain_overrides.csv")
        if os.path.exists(p):
            ov = {(o["pdb"], o["chain_a"], o["chain_b"]): (o["use_a"], o["use_b"]) for o in csv.DictReader(open(p))}
        tmp = tempfile.mkdtemp(); res = []
        for k, r in enumerate(live, 1):
            pdb, ca, cb = r["pdb"], r["chain_a"], r["chain_b"]; ua, ub = ov.get((pdb, ca, cb), (ca, cb))
            src = os.path.join(ROOT, "data", "pdb", pdb + ".pdb"); clean = os.path.join(tmp, "c.pdb"); hyd = os.path.join(tmp, "h.pdb")
            try:
                try:
                    with contextlib.redirect_stdout(io.StringIO()):
                        preprocess(src, ua, ub, clean)
                    add_hydrogens(clean, hyd)
                except Exception:
                    with contextlib.redirect_stdout(io.StringIO()):
                        preprocess(src, ua, ub, clean, convert_modified=True)
                    add_hydrogens(clean, hyd)
                a = analyze_interface(hyd, ua, ub, pdb)
                c = tally(a["hbond_details"])
                res.append([pdb, ca, cb, a["num_hbonds"]] + [c[x] for x in cols[4:]])
                print(f"[{k}/{len(live)}] {pdb}:{ca}{cb} hb={a['num_hbonds']} {c}")
            except Exception as e:
                print(f"[{k}/{len(live)}] {pdb}:{ca}{cb} FAILED {str(e)[:80]}")
        with open(per, "w", newline="") as f:
            w = csv.writer(f); w.writerow(cols); w.writerows(res)
    rows = list(csv.DictReader(open(per)))
    text = summarize(rows)
    open(os.path.join(out, "composition_summary.txt"), "w").write(text + "\n"); print(text)

if __name__ == "__main__":
    main("--summary-only" in sys.argv)
