"""Download PDB files from RCSB into data/pdb/ for every interface in a table.
Usage (from the project folder):
    python code/download_data.py                 # all 319 interfaces of Table I
    python code/download_data.py data/paper_table2_high_res.csv    # just the 54 of Table II
Entries RCSB no longer serves are written to outputs/download_failures.txt and skipped.
"""
import csv, os, sys, urllib.request
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
table = sys.argv[1] if len(sys.argv) > 1 else os.path.join(ROOT, "data", "paper_table1_all_interfaces.csv")
out = os.path.join(ROOT, "data", "pdb"); os.makedirs(out, exist_ok=True)
os.makedirs(os.path.join(ROOT, "outputs"), exist_ok=True)
ids = sorted({r["pdb"] for r in csv.DictReader(open(table))})
failed = []
for i, pdb in enumerate(ids, 1):
    dest = os.path.join(out, pdb + ".pdb")
    if os.path.exists(dest):
        continue
    try:
        urllib.request.urlretrieve(f"https://files.rcsb.org/download/{pdb.upper()}.pdb", dest)
        print(f"[{i}/{len(ids)}] {pdb}")
    except Exception as e:
        print(f"[{i}/{len(ids)}] {pdb} FAILED: {e}"); failed.append(pdb)
if failed:
    open(os.path.join(ROOT, "outputs", "download_failures.txt"), "w").write("\n".join(failed) + "\n")
    print(len(failed), "failed; see outputs/download_failures.txt")
