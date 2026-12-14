"""
runProject.py -- reproduces the analysis in Xu, Tsai & Nussinov (1997).
Run from this folder with no arguments:   python runProject.py

ORDER OF SCRIPTS (all in code/):
  0. (once, needs internet)  python code/download_data.py   -> fills data/pdb/ from Table I
  1. code/run_interfaces.py  runs on every interface of data/paper_table1_all_interfaces.csv (the paper's
        319) that has a PDB file in data/pdb/, if pdb2pqr is installed and at least 10 files are present:
          preprocess_pdb.py -> keep the 2 interface chains, drop water/HETATM/old hydrogens
          PDB2PQR           -> add hydrogens (AMBER)
          hbond_detector.py -> H-bonds (d<3.9, H..A<2.5, theta/phi/gamma>90) and salt bridges (<=4.0 A)
        writes outputs/my_results_live.csv and outputs/run_failures.csv (what failed and why)
     Otherwise this step is SKIPPED and data/my_recorded_results.csv (counts from my own earlier
     runs on 10 interfaces) is used instead. The console says which was used.
  2. code/compare_results.py compares with the paper
        writes outputs/comparison.csv, outputs/summary.txt, outputs/hbond_comparison.png
(code/visualize_interface.py is an optional 3D viewer and is not run here.)
"""
import csv, glob, importlib.util, os, subprocess, sys
ROOT = os.path.dirname(os.path.abspath(__file__)); PY = sys.executable
os.makedirs(os.path.join(ROOT, "outputs"), exist_ok=True)
n_pdb = len(glob.glob(os.path.join(ROOT, "data", "pdb", "*.pdb")))
mine, label = os.path.join(ROOT, "data", "my_recorded_results.csv"), "recorded results from my earlier runs on 10 interfaces (data/my_recorded_results.csv)"
if n_pdb >= 10 and importlib.util.find_spec("pdb2pqr") is not None:
    live = os.path.join(ROOT, "outputs", "my_results_live.csv")
    print(f"Step 1: running the full pipeline on the {n_pdb} PDB files in data/pdb/ ...")
    if subprocess.run([PY, os.path.join(ROOT, "code", "run_interfaces.py"), live]).returncode == 0:
        mine, label = live, f"live run of code/run_interfaces.py on {n_pdb} PDB files"
    else:
        print("Live run produced no results; falling back to recorded results.")
else:
    print(f"Step 1 skipped: need at least 10 PDB files in data/pdb/ (found {n_pdb}) and pdb2pqr installed. Using recorded results.")
print("Step 2: comparing with the paper ...")
sys.exit(subprocess.run([PY, os.path.join(ROOT, "code", "compare_results.py"), mine, label]).returncode)
