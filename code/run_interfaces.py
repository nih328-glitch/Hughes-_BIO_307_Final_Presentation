"""Batch pipeline. For every interface in data/paper_table1_all_interfaces.csv whose PDB file is
in data/pdb/:
  1. preprocess_pdb.preprocess -> keep only the two interface chains (no water/HETATM/old hydrogens)
  2. add hydrogens with PDB2PQR (AMBER force field)
  3. hbond_detector.analyze_interface -> count cross-chain H-bonds and salt bridges
Writes outputs/my_results_live.csv (pdb,chain_a,chain_b,my_hb,my_sb,my_sb_residue_pairs) and
outputs/run_failures.csv (interface, reason) for anything that could not be processed.
Usage: python code/run_interfaces.py [out.csv]
       python code/run_interfaces.py --only-failed   (rerun just the interfaces in outputs/run_failures.csv
                                                      and merge them into my_results_live.csv)
       python code/run_interfaces.py --only 4rub:CV,2ltn:CD
                                                     (rerun just these interfaces and merge them in)
Files for failed interfaces are kept under outputs/failed_files/ so they can be rerun by hand.
"""
import csv, os, shutil, subprocess, sys, tempfile, contextlib, io
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE)
from preprocess_pdb import preprocess
from hbond_detector import analyze_interface

def _pdb2pqr_error(output):
    """Pick the useful line out of PDB2PQR's log.

    PDB2PQR logs the real problem as a CRITICAL line, then raises a bare
    RuntimeError, so the last line of its output is often just
    "RuntimeError" with no explanation.
    """
    lines = [l.strip() for l in output.strip().splitlines() if l.strip()]
    if not lines:
        return "no output"
    critical = [l[len("CRITICAL:"):].strip() for l in lines
                if l.startswith("CRITICAL:") and "Giving up" not in l]
    critical = [l for l in critical if l]
    if critical:
        return critical[0]
    return lines[-1]


def add_hydrogens(clean_pdb, out_pdb):
    r = subprocess.run([sys.executable, "-m", "pdb2pqr", "--ff=AMBER", "--pdb-output", out_pdb, clean_pdb, out_pdb + ".pqr"],
                       capture_output=True, text=True)
    if r.returncode != 0 or not os.path.exists(out_pdb):
        log_path = out_pdb + ".pdb2pqr.log"
        with open(log_path, "w") as log:
            log.write(r.stdout + "\n" + r.stderr)
        raise RuntimeError("PDB2PQR failed: " + _pdb2pqr_error(r.stderr or r.stdout)[:300])

def _tag(r):
    return f"{r['pdb']}:{r['chain_a']}{r['chain_b']}"


def _read_csv(path):
    if not os.path.exists(path):
        return []
    with open(path, newline="") as f:
        return list(csv.DictReader(f))


def main(out_csv, only_failed=False, only=None):
    table = os.path.join(ROOT, "data", "paper_table1_all_interfaces.csv")
    rows = [r for r in csv.DictReader(open(table))
            if os.path.exists(os.path.join(ROOT, "data", "pdb", r["pdb"] + ".pdb"))]
    fpath = os.path.join(os.path.dirname(out_csv), "run_failures.csv")
    prev, prev_failures = [], []
    redo = None
    if only_failed:
        redo = {r["interface"] for r in _read_csv(fpath)}
        print(f"Rerunning only the interfaces listed in run_failures.csv")
    elif only:
        redo = set(only)
        unknown = redo - {_tag(r) for r in rows}
        if unknown:
            print(f"WARNING: not in the table (or no PDB file): {', '.join(sorted(unknown))}")
    if redo is not None:
        # Rerun only these interfaces; keep every other earlier result and failure.
        rows = [r for r in rows if _tag(r) in redo]
        prev = [r for r in _read_csv(out_csv) if _tag(r) not in redo]
        prev_failures = [(f["interface"], f["reason"]) for f in _read_csv(fpath)
                         if f["interface"] not in redo]
    print(f"{len(rows)} interfaces to process")
    ov = {}
    ovp = os.path.join(ROOT, "data", "chain_overrides.csv")
    if os.path.exists(ovp):
        ov = {(o["pdb"], o["chain_a"], o["chain_b"]): (o["use_a"], o["use_b"]) for o in csv.DictReader(open(ovp))}
    tmp = tempfile.mkdtemp(); results, failures = [], []
    keep_dir = os.path.join(os.path.dirname(out_csv), "failed_files")
    for k, r in enumerate(rows, 1):
        pdb, ca, cb = r["pdb"], r["chain_a"], r["chain_b"]
        tag = f"{pdb}:{ca}{cb}"
        use_a, use_b = ov.get((pdb, ca, cb), (ca, cb))
        try:
            clean = os.path.join(tmp, f"{pdb}_{ca}{cb}_clean.pdb"); hyd = os.path.join(tmp, f"{pdb}_{ca}{cb}_h.pdb")
            with contextlib.redirect_stdout(io.StringIO()):
                preprocess(os.path.join(ROOT, "data", "pdb", pdb + ".pdb"), use_a, use_b, clean)
            add_hydrogens(clean, hyd)
            res = analyze_interface(hyd, use_a, use_b, pdb)
            results.append((pdb, ca, cb, res["num_hbonds"], res["num_salt_bridges"], res["num_sb_residue_pairs"]))
            print(f"[{k}/{len(rows)}] {tag}: hb={res['num_hbonds']} sb={res['num_salt_bridges']}")
        except Exception as e:
            reason = f"{type(e).__name__}: {e}" if not isinstance(e, RuntimeError) else str(e)
            failures.append((tag, reason[:300])); print(f"[{k}/{len(rows)}] {tag}: FAILED ({reason})")
            # Keep this interface's intermediate files for rerunning by hand.
            os.makedirs(keep_dir, exist_ok=True)
            for name in os.listdir(tmp):
                if name.startswith(f"{pdb}_{ca}{cb}_"):
                    shutil.copy(os.path.join(tmp, name), keep_dir)
    with open(out_csv, "w", newline="") as f:
        w = csv.writer(f); w.writerow(["pdb", "chain_a", "chain_b", "my_hb", "my_sb", "my_sb_residue_pairs"])
        w.writerows([(r["pdb"], r["chain_a"], r["chain_b"], r["my_hb"], r["my_sb"], r["my_sb_residue_pairs"]) for r in prev])
        w.writerows(results)
    with open(os.path.join(os.path.dirname(out_csv), "run_failures.csv"), "w", newline="") as f:
        w = csv.writer(f); w.writerow(["interface", "reason"]); w.writerows(prev_failures + failures)
    print(f"done: {len(results)} succeeded, {len(failures)} failed (see run_failures.csv)")
    return len(results) > 0

if __name__ == "__main__":
    argv = sys.argv[1:]
    only = None
    if "--only" in argv:
        i = argv.index("--only")
        if i + 1 >= len(argv):
            sys.exit("--only needs a list such as 4rub:CV,2ltn:CD")
        only = [t.strip() for t in argv[i + 1].split(",") if t.strip()]
        del argv[i:i + 2]
    args = [a for a in argv if not a.startswith("--")]
    out = args[0] if args else os.path.join(ROOT, "outputs", "my_results_live.csv")
    sys.exit(0 if main(out, only_failed="--only-failed" in argv, only=only) else 2)
