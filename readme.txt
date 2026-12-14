BIOE 307 / CSE 307 FINAL PROJECT -- Niara Hughes
Reproduction of: Xu, Tsai & Nussinov (1997), "Hydrogen bonds and salt bridges across
protein-protein interfaces," Protein Engineering 10(9):999-1012  (OriginalPaper.pdf)

======================================================================
1. WHAT THIS PROJECT TESTS
======================================================================
Hypothesis of the paper: protein-protein interfaces are held together by a measurable number
of hydrogen bonds and salt bridges (about 10.7 H-bonds and about 2 salt bridges per interface
on average over 319 interfaces). The number of interface H-bonds grows with buried surface
area (r = 0.89), and interface H-bonds are less ideal in geometry than H-bonds inside a
single chain.

What I reproduce: the counting. I wrote (with LLM help, see section 5) a Python pipeline that
finds H-bonds and salt bridges ACROSS the two chains of an interface using the paper's rules.
I run it on the paper's interfaces (Table I, 319 interfaces) and compare
 (a) per interface, against the 54 interfaces whose counts are printed in Table II, and
 (b) overall, against the paper's averages per interface.
Not reproduced: the intra-chain control.

======================================================================
2. HOW TO RUN (no inputs needed)
======================================================================
    pip install -r requirements.txt        (or: conda env create -f environment.yml)
    python code/download_data.py           (once; needs internet; fills data/pdb/ from RCSB)
    python runProject.py

runProject.py runs two steps:
  Step 1 (live pipeline) runs if data/pdb/ has at least 10 PDB files and pdb2pqr is installed.
         It processes every Table I interface that has a PDB file. Outputs:
           outputs/my_results_live.csv   my counts per interface
           outputs/run_failures.csv      interfaces that could not be processed, with the reason
  Step 2 compares with the paper. If Step 1 did not run, it uses data/my_recorded_results.csv
         (counts from my own earlier runs on 10 interfaces). The console says which was used.
Deleting everything in outputs/ and re-running regenerates it. A full run does 319 PDB2PQR
calls, so expect it to take a while.

======================================================================
3. SCRIPTS IN code/
======================================================================
download_data.py     Usage: python code/download_data.py [table.csv]
                     Downloads every PDB file in the table (default: all of Table I) into data/pdb/.
                     Entries RCSB no longer serves go to outputs/download_failures.txt.
preprocess_pdb.py    Usage: python code/preprocess_pdb.py in.pdb A B out.pdb
                     Keeps only standard amino-acid residues of the two interface chains (comma-separate
                     several chains, e.g. E,F,G). Removes water, ligands/HETATM, other chains, old hydrogens.
hbond_detector.py    Usage: python code/hbond_detector.py hydrogenated.pdb A B --csv out.csv --name 1gma --details
                     Prints H-bonds and salt bridges between side A and side B. --details also prints each
                     donor | hydrogen | acceptor with distance and angles.
                       H-bond: donor-acceptor d < 3.9 A, H...acceptor < 2.5 A, and theta (D-H-A),
                       phi (D-A-antecedent), gamma (H-A-antecedent) all > 90 degrees.
                       Salt bridge: donor/acceptor atoms within 4.0 A (Lys NZ; Arg NE/NH1/NH2; His ND1/NE2;
                       N-terminus; Asp OD1/OD2; Glu OE1/OE2; C-terminus). Reported as atom pairs, and also as
                       unique residue pairs.
run_interfaces.py    Usage: python code/run_interfaces.py outputs/my_results_live.csv
                     For each interface: preprocess -> PDB2PQR hydrogens (AMBER) -> hbond_detector.
compare_results.py   Usage: python code/compare_results.py my_results.csv "label"
visualize_interface.py  Optional matplotlib 3D viewer; NOT used by runProject.py and not a WebGL viewer.
runProject.py        (project root) runs the steps above in order.

======================================================================
4. DATA IN data/
======================================================================
paper_table1_all_interfaces.csv   All 319 interfaces (PDB code, chain A, chain B), transcribed from Table I.
paper_table2_high_res.csv         The 54 high-resolution interfaces with the paper's resolution, buried ASA,
                                  H-bond count (hb), salt-bridge count (sb) and water count (nw), from Table II.
chain_overrides.csv               Where the current PDB file's chain labels differ from the 1997 entry
                                  (1cho: enzyme is now chains E,F,G instead of E).
my_recorded_results.csv           My counts from earlier runs on 10 interfaces (see caveat in section 7).
pdb/                              The PDB files (fetch with code/download_data.py).
Which chains: the paper analysed interfaces between exactly two chains (1,629 two-chain interfaces
in the PDB, 376 non-homologous, 319 X-ray structures under 3.0 A after removing NMR and models).
Each Table I row names the two chains of one interface, and my pipeline keeps exactly those two.
Why some interfaces may be missing from a live run: files no longer served by RCSB, chain labels
that changed since 1997, or PDB2PQR failures on unusual residues. Every such case is listed with its
reason in outputs/run_failures.csv or outputs/download_failures.txt; nothing is silently dropped.
Water, ligands and non-interface chains are removed because the paper counts protein-protein bonds only.
Alternate conformations (altlocs) are reduced to the first one, because PDB2PQR otherwise reports a gap in the
structure (this was the cause of the failure on 2hmz).

======================================================================
5. HOW THE CODE WAS PRODUCED
======================================================================
The scripts were written with Claude (an LLM) at my direction, using the paper's Methods section;
I ran them and checked outputs against Table II by hand. All LLM-generated code is in code/.
My first attempt used ChimeraX's built-in H-bond tool; I replaced it with this code at my
professor's direction, and no ChimeraX numbers are used here.

======================================================================
6. OUTPUTS (outputs/) AND HOW TO READ THEM
======================================================================
my_results_live.csv    One row per interface I processed.
run_failures.csv       Interfaces that failed and why.
comparison.csv         Interfaces in both my run and Table II: paper vs mine H-bonds and salt bridges.
summary.txt            Per-interface mean, SD and Pearson r vs Table II, plus averages per interface
                       over everything I ran vs the paper's averages (10.69 H-bonds, 1.95 salt bridges).
hbond_comparison.png   Left: paper vs my H-bonds per interface; points on the dashed line agree exactly.
                       Right: average H-bonds and salt bridges per interface, paper vs mine.
How this reproduces the paper: agreement is judged by (a) a high correlation with Table II per interface and
(b) similar averages per interface. My results from the full run (317 of 319 interfaces ran; all 54 Table II
interfaces):
  H-bonds, per interface vs Table II (n = 54): Pearson r = 0.984; 23 exact matches, 36 within +/-1;
     mean 9.69 (mine) vs 10.33 (paper). Over all 317: 9.92 vs the paper's 10.69 per interface.
     The paper's largest interface, 2ltn:CD, has 74 H-bonds in the paper and 72 in mine.
  Salt bridges: counted as charged atom pairs, 4.16 per interface (per-interface r = 0.89); counted as unique
     residue pairs, 2.17 per interface, total 687 vs the paper's 623 (per-interface r = 0.96).
  Buried area (code/area_correlation.py): area = SASA(A) + SASA(B) - SASA(complex), 1.4 A probe. Mine vs Table II
     area: r = 0.976 (mean 1822 vs 1738 A^2). H-bonds vs buried area over all 317 interfaces: r = 0.902 vs the
     paper's 0.89 (Table II interfaces only: mine 0.853, the paper's own numbers 0.759).
  Composition (code/composition.py; Tables III and IV of the paper), % of H-bonds, mine vs paper:
     O-O 12.0 vs 15.2; N-N 0.6 vs 0.7; O-N 87.3 vs 83.5.  Main-main 24.6 vs 22.6; main-side 42.4 vs 35.4;
     side-side 33.0 vs 39.3. The paper's "expected percentage" rows (its Eq. 4) were not reproduced.
  Figures (code/make_paper_figures.py): Fig. 2a, 2b and 3 of the paper redrawn from my counts; fit n = 4.81 s x 1e-3
     vs the paper's 5.34 s x 1e-3.
Only 2 interfaces could not be reproduced (outputs/run_failures.csv): 1aab (the current entry is a 1995 NMR
structure with only chain A; the paper used X-ray structures) and 1hjj (the ID now refers to a 2003 structure with
only chain A). An earlier run had 22 failures; they were fixed by dropping residues missing backbone atoms, handling
alternate conformations, dropping a chain-starting proline missing atoms, and keeping unidentified (UNK) residues as
alanine stubs (7ins chain G, so those 3 interfaces are approximate).

======================================================================
7. KNOWN LIMITATIONS
======================================================================
 - data/my_recorded_results.csv holds counts from an earlier run on 10 interfaces (before the phi/gamma tests were
   added); it is only used as a fallback when no PDB files are present.
 - Hydrogens come from PDB2PQR, not HBPLUS's own placement or MolProbity/Reduce, so small
   differences from the paper are expected.
 - Salt bridges counted as atom pairs are about twice the paper's numbers (see below). My code counts every
   charged atom pair within 4.0 A (one Arg-Asp contact can be up to 6 pairs). Counting unique residue pairs
   instead gives 687 salt bridges over 317 interfaces (2.17 each) vs the paper's 623 over 319 (1.95), so
   residue pairs match the paper's convention much better. Both numbers are reported.
 - The paper's printed Arg atom list ("N-zeta, N-zeta, N-eta1, N-eta2") has a repeated symbol; I used NE, NH1, NH2.
 - The intra-chain comparison (~98,599 bonds) was not reproduced.
