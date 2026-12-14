"""Compare my counts with the paper.
Usage: python code/compare_results.py <my_results.csv> [label]
Needs columns pdb,chain_a,chain_b,my_hb,my_sb. Writes to outputs/:
  comparison.csv   per-interface paper vs mine, for interfaces in the paper's Table II (54 high-resolution)
  summary.txt      per-interface agreement (mean, SD, Pearson r) and totals over everything I ran
  hbond_comparison.png
"""
import csv, os, sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(ROOT, "outputs")
PAPER_N, PAPER_HB, PAPER_SB = 319, 3442, 623      # paper: totals over all 319 interfaces
PAPER_HB_MEAN = 10.69                              # the paper states 10.69 per interface (3442/319 = 10.79)

def main(mine_csv, label):
    paper = {(r["pdb"], r["chain_a"], r["chain_b"]): r
             for r in csv.DictReader(open(os.path.join(ROOT, "data", "paper_table2_high_res.csv")))}
    mine = list(csv.DictReader(open(mine_csv)))
    keys = [(m["pdb"], m["chain_a"], m["chain_b"]) for m in mine]
    pairs = [(k, paper[k], m) for k, m in zip(keys, mine) if k in paper]
    ids = [f"{k[0]}:{k[1]}{k[2]}" for k, _, _ in pairs]
    ph = np.array([int(p["paper_hb"]) for _, p, _ in pairs]); mh = np.array([int(m["my_hb"]) for _, _, m in pairs])
    ps = np.array([int(p["paper_sb"]) for _, p, _ in pairs]); ms = np.array([int(m["my_sb"]) for _, _, m in pairs])
    has_rp = bool(mine) and bool(mine[0].get("my_sb_residue_pairs"))
    mrp = np.array([int(m["my_sb_residue_pairs"]) for _, _, m in pairs]) if has_rp else None
    os.makedirs(OUT, exist_ok=True)
    with open(os.path.join(OUT, "comparison.csv"), "w", newline="") as f:
        w = csv.writer(f); w.writerow(["interface", "paper_hb", "my_hb", "diff_hb", "paper_sb", "my_sb_atom_pairs", "my_sb_residue_pairs"])
        for i, n in enumerate(ids): w.writerow([n, ph[i], mh[i], mh[i] - ph[i], ps[i], ms[i], "" if mrp is None else mrp[i]])
    r_h = np.corrcoef(ph, mh)[0, 1] if len(ids) > 2 else float("nan")
    r_s = np.corrcoef(ps, ms)[0, 1] if len(ids) > 2 and ps.std() > 0 and ms.std() > 0 else float("nan")
    allhb = np.array([int(m["my_hb"]) for m in mine]); allsb = np.array([int(m["my_sb"]) for m in mine])
    lines = [f"Source of my numbers: {label}",
             f"Interfaces I ran: {len(mine)} of the paper's {PAPER_N}",
             f"--- Per-interface check against Table II ({len(ids)} interfaces in both) ---",
             f"H-bonds:      paper mean {ph.mean():.2f} (SD {ph.std(ddof=1):.2f}) | mine mean {mh.mean():.2f} (SD {mh.std(ddof=1):.2f}) | Pearson r = {r_h:.3f} | mean diff = {(mh-ph).mean():+.2f}",
             f"Salt bridges: paper mean {ps.mean():.2f} | mine mean {ms.mean():.2f} | Pearson r = {r_s:.3f} | mean diff = {(ms-ps).mean():+.2f}",
             *([f"Salt bridges (unique residue pairs): mine mean {mrp.mean():.2f} | Pearson r = {np.corrcoef(ps, mrp)[0,1]:.3f} | mean diff = {(mrp-ps).mean():+.2f}"] if has_rp and ps.std() > 0 and mrp.std() > 0 else []),
             f"Exact H-bond matches: {int((ph == mh).sum())} of {len(ids)}; within +/-1: {int((abs(ph-mh) <= 1).sum())}",
             f"--- Totals over everything I ran ({len(mine)} interfaces) vs paper (all {PAPER_N}) ---",
             f"H-bonds per interface: mine {allhb.mean():.2f} vs paper {PAPER_HB_MEAN:.2f} as stated (paper total {PAPER_HB}, SD 12.35)",
             f"Salt bridges per interface (atom pairs): mine {allsb.mean():.2f} vs paper {PAPER_SB/PAPER_N:.2f} (paper total {PAPER_SB})"]
    if has_rp:
        allrp = np.array([int(m["my_sb_residue_pairs"]) for m in mine])
        lines.append(f"Salt bridges per interface (unique residue pairs): mine {allrp.mean():.2f} vs paper {PAPER_SB/PAPER_N:.2f} (mine total {int(allrp.sum())} vs paper total {PAPER_SB})")
    open(os.path.join(OUT, "summary.txt"), "w").write("\n".join(lines) + "\n")
    print("\n".join(lines))
    fig, ax = plt.subplots(1, 2, figsize=(11, 4.6))
    m = max(ph.max(), mh.max()) + 2
    ax[0].plot([0, m], [0, m], "--", color="gray", label="perfect agreement")
    ax[0].scatter(ph, mh, color="#1f6feb")
    if len(ids) <= 15:
        for i, p in enumerate(ids): ax[0].annotate(p, (ph[i], mh[i]), fontsize=8, xytext=(3, 3), textcoords="offset points")
    ax[0].set(xlabel="Paper (Xu 1997 Table II) H-bonds", ylabel="My code H-bonds", title=f"H-bonds per interface (n={len(ids)}), r = {r_h:.2f}")
    ax[0].legend(loc="upper left")
    labels = ["H-bonds", "salt bridges\n(atom pairs)"] + (["salt bridges\n(residue pairs)"] if has_rp else [])
    pv = [PAPER_HB_MEAN, PAPER_SB / PAPER_N] + ([PAPER_SB / PAPER_N] if has_rp else [])
    mv = [allhb.mean(), allsb.mean()] + ([allrp.mean()] if has_rp else [])
    x = np.arange(len(labels)); w = 0.38
    ax[1].bar(x - w/2, pv, w, label="paper (319)", color="#8b949e"); ax[1].bar(x + w/2, mv, w, label=f"mine ({len(mine)})", color="#d29922")
    ax[1].set_xticks(x); ax[1].set_xticklabels(labels, fontsize=8); ax[1].set(title="Average per interface"); ax[1].legend()
    fig.suptitle(f"Reproduction vs. paper ({label})", fontsize=9)
    fig.tight_layout(); fig.savefig(os.path.join(OUT, "hbond_comparison.png"), dpi=160)
    print("wrote outputs/comparison.csv, summary.txt, hbond_comparison.png")

if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2] if len(sys.argv) > 2 else "custom")
