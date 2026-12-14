"""
hbond_detector.py

Recreates the hydrogen-bond and salt-bridge detection criteria from:
Xu, Tsai & Nussinov (1997), "Hydrogen bonds and salt bridges across
protein-protein interfaces," Protein Engineering 10(9), 999-1012.

CORE CRITERIA IMPLEMENTED (from the paper's Methods section, citing
Baker and Hubbard 1984 / McDonald and Thornton 1994):
  - donor-acceptor distance  d < 3.9 A
  - hydrogen-acceptor distance r < 2.5 A
  - donor-H-acceptor angle theta > 90 degrees

ANGLES: the full HBPLUS angle set is implemented: theta (D-H-A), phi
(D-A-antecedent) and gamma (H-A-antecedent) must all be > 90 degrees.
The acceptor's antecedent is taken as the nearest non-hydrogen atom
within 1.95 A of the acceptor. If none is found (e.g. a truncated
residue) phi/gamma are skipped for that pair and a note is recorded.

SALT BRIDGES: per the paper, distance <= 4.0 A between specified
charged donor and acceptor atoms. No hydrogens needed for this part.
NOTE: the paper's printed atom list says "Nz, Nh1 and Nh2 of Arg" --
Nz is actually Lysine's atom name. Standard PDB atom names for
Arginine's guanidinium nitrogens are NE, NH1, NH2. This script uses
the standard names, on the assumption the paper's text has an
OCR/typesetting error (Greek letter mixup). Verify if comparing
numbers closely.

REQUIRES hydrogens to already be added to the input PDB file (e.g.
via PDB2PQR) before running the hydrogen-bond detection. Salt bridge
detection does not need hydrogens.
"""

import itertools
import numpy as np
from Bio.PDB import PDBParser
from Bio.PDB.Polypeptide import is_aa

# ---------------------------------------------------------------------------
# Distance / angle thresholds (from the paper's Methods section)
# ---------------------------------------------------------------------------
DONOR_ACCEPTOR_MAX_DIST = 3.9   # Angstrom
HYDROGEN_ACCEPTOR_MAX_DIST = 2.5  # Angstrom
MIN_DONOR_H_ACCEPTOR_ANGLE = 90.0  # degrees (theta)
MIN_DONOR_ACCEPTOR_ANTECEDENT_ANGLE = 90.0  # degrees (phi)
MIN_H_ACCEPTOR_ANTECEDENT_ANGLE = 90.0  # degrees (gamma)
MAX_BOND_LENGTH_H = 1.2  # Angstrom, used to find which H is attached to a donor
MAX_HEAVY_BOND_LENGTH = 1.95  # Angstrom, generous upper bound covering C-O, C-N, C-C, C-S bonds
SALT_BRIDGE_MAX_DIST = 4.0  # Angstrom

# ---------------------------------------------------------------------------
# Generic donor / acceptor rules
# ---------------------------------------------------------------------------
# Elements that can ever act as a donor (if bonded to an H) or acceptor
# (if it has an available lone pair).
DONOR_CAPABLE_ELEMENTS = {"N", "O", "S"}
ACCEPTOR_CAPABLE_ELEMENTS = {"N", "O", "S"}

# Atoms that are nitrogen/oxygen but have NO available lone pair for
# accepting (they are donor-only in practice). Keyed by (resname, atom name).
ACCEPTOR_EXCLUSIONS = {
    # backbone amide nitrogen: lone pair delocalized into the carbonyl,
    # not a real H-bond acceptor. Applies to every residue's main-chain N.
    ("ANY", "N"),
    # charged / fully-donor side-chain nitrogens
    ("ARG", "NE"), ("ARG", "NH1"), ("ARG", "NH2"),
    ("LYS", "NZ"),
    ("ASN", "ND2"),
    ("GLN", "NE2"),
    ("TRP", "NE1"),
}

# ---------------------------------------------------------------------------
# Salt bridge atom definitions (paper's Methods, with the Arg correction noted above)
# ---------------------------------------------------------------------------
SALT_BRIDGE_DONOR_ATOMS = {
    ("LYS", "NZ"),
    ("ARG", "NE"), ("ARG", "NH1"), ("ARG", "NH2"),
    ("HIS", "ND1"), ("HIS", "NE2"),
    # N-terminus amide N is handled separately (see is_salt_donor)
}
SALT_BRIDGE_ACCEPTOR_ATOMS = {
    ("GLU", "OE1"), ("GLU", "OE2"),
    ("ASP", "OD1"), ("ASP", "OD2"),
    # C-terminus carboxyl oxygens handled separately (see is_salt_acceptor)
}


def load_structure(pdb_path, structure_id="X"):
    parser = PDBParser(QUIET=True)
    return parser.get_structure(structure_id, pdb_path)


def _normalize_chain_ids(chain_ids):
    """Accept either a single chain id string ('A') or multiple, as a
    list/tuple (['E','F','G']) or a comma-separated string ('E,F,G').
    Returns a list of chain id strings, in the given order."""
    if isinstance(chain_ids, (list, tuple)):
        return list(chain_ids)
    return [c.strip() for c in str(chain_ids).split(",") if c.strip()]


def get_chain_protein_atoms(model, chain_ids):
    """Return all atoms belonging to standard amino acid residues, across
    one or more chains (e.g. a protein split into chains E, F, G in the
    PDB file). Explicitly excludes waters and other HETATM records."""
    chain_ids = _normalize_chain_ids(chain_ids)
    atoms = []
    for chain_id in chain_ids:
        chain = model[chain_id]
        for residue in chain:
            if is_aa(residue, standard=True):
                for atom in residue:
                    atoms.append(atom)
    return atoms


def get_chain_protein_residues(model, chain_ids):
    """Same idea as get_chain_protein_atoms, but returns the Residue
    objects in order across all given chains, for terminus detection.
    The very first residue of the first chain is treated as the
    N-terminus, and the very last residue of the last chain is treated
    as the C-terminus -- chain breaks in the *middle* of the list (e.g.
    E -> F -> G, all one real protein) are NOT treated as termini."""
    chain_ids = _normalize_chain_ids(chain_ids)
    residues = []
    for chain_id in chain_ids:
        chain = model[chain_id]
        for residue in chain:
            if is_aa(residue, standard=True):
                residues.append(residue)
    return residues


def is_donor(atom):
    """An atom can donate if it is N/O/S AND has at least one hydrogen
    bonded to it (found by proximity, since PDB files don't record bonds
    explicitly)."""
    element = atom.element.strip().upper()
    if element not in DONOR_CAPABLE_ELEMENTS:
        return False
    return len(attached_hydrogens(atom)) > 0


def is_acceptor(atom):
    """An atom can accept if it is N/O/S, is not in the exclusion list,
    and (for nitrogens especially) still has an available lone pair."""
    element = atom.element.strip().upper()
    if element not in ACCEPTOR_CAPABLE_ELEMENTS:
        return False
    resname = atom.get_parent().get_resname()
    atom_name = atom.get_name()
    if (resname, atom_name) in ACCEPTOR_EXCLUSIONS:
        return False
    if ("ANY", atom_name) in ACCEPTOR_EXCLUSIONS:
        return False
    return True


def attached_hydrogens(heavy_atom, hydrogen_pool=None):
    """Find hydrogen atoms bonded to a heavy atom, found by distance only
    (no explicit connectivity in a PDB file). hydrogen_pool should be all H
    atoms in the same residue (pass it in for speed on large structures);
    if None, searches the parent residue's atoms."""
    residue = heavy_atom.get_parent()
    candidates = hydrogen_pool if hydrogen_pool is not None else residue
    found = []
    for atom in candidates:
        if atom.element.strip().upper() != "H":
            continue
        if atom.get_parent() is not residue:
            continue
        if heavy_atom - atom < MAX_BOND_LENGTH_H:
            found.append(atom)
    return found


def find_antecedent(acceptor_atom):
    """Find the acceptor's 'antecedent' atom: the heavy (non-hydrogen) atom
    it is covalently bonded to, e.g. a carbonyl oxygen's antecedent is its
    carbon, a carboxylate oxygen's antecedent is its carbon, a ring
    nitrogen's antecedent is a ring carbon. Found generically by distance
    (no hardcoded per-residue bond table), since PDB files don't record
    bonds explicitly. If an atom has more than one heavy neighbor within
    range (e.g. a ring nitrogen with two ring-carbon neighbors), the
    NEAREST one is used -- a documented simplification, since HBPLUS's
    own antecedent choice is not fully specified in the paper's text.
    Returns None if no heavy neighbor is found (should be rare for a real
    acceptor atom; callers should treat that as "antecedent check skipped").
    """
    residue = acceptor_atom.get_parent()
    acceptor_coord = acceptor_atom.get_coord()
    best_atom = None
    best_dist = None
    for atom in residue:
        if atom is acceptor_atom:
            continue
        if atom.element.strip().upper() == "H":
            continue
        dist = np.linalg.norm(atom.get_coord() - acceptor_coord)
        if dist < MAX_HEAVY_BOND_LENGTH:
            if best_dist is None or dist < best_dist:
                best_dist = dist
                best_atom = atom
    return best_atom


def angle_degrees(p1, p2, p3):
    """Angle at vertex p2, formed by points p1-p2-p3, in degrees."""
    v1 = p1 - p2
    v2 = p3 - p2
    cos_angle = np.dot(v1, v2) / (np.linalg.norm(v1) * np.linalg.norm(v2))
    cos_angle = np.clip(cos_angle, -1.0, 1.0)
    return np.degrees(np.arccos(cos_angle))


def find_hydrogen_bonds(chain_a_atoms, chain_b_atoms):
    """Find hydrogen bonds where the donor is in one chain and the
    acceptor is in the other (checks both directions). Applies all
    three of HBPLUS's geometric criteria from the paper's Methods
    section: donor-acceptor distance (d), hydrogen-acceptor distance
    (r), donor-H-acceptor angle (theta), donor-acceptor-antecedent
    angle (phi), and hydrogen-acceptor-antecedent angle (gamma).
    If an acceptor has no identifiable antecedent atom, the phi/gamma
    checks are skipped for that pair (noted in the returned tuple)
    rather than rejecting the bond outright.

    Returns a list of tuples:
    (donor_atom, hydrogen_atom, acceptor_atom, d_dist, theta, phi, gamma, note)
    """
    bonds = []
    donors_a = [a for a in chain_a_atoms if is_donor(a)]
    acceptors_b = [a for a in chain_b_atoms if is_acceptor(a)]
    donors_b = [a for a in chain_b_atoms if is_donor(a)]
    acceptors_a = [a for a in chain_a_atoms if is_acceptor(a)]

    def check_pairs(donors, acceptors):
        for donor in donors:
            d_coord = donor.get_coord()
            for h in attached_hydrogens(donor):
                h_coord = h.get_coord()
                for acceptor in acceptors:
                    a_coord = acceptor.get_coord()
                    d_dist = np.linalg.norm(d_coord - a_coord)
                    if d_dist >= DONOR_ACCEPTOR_MAX_DIST:
                        continue
                    r_dist = np.linalg.norm(h_coord - a_coord)
                    if r_dist >= HYDROGEN_ACCEPTOR_MAX_DIST:
                        continue
                    theta = angle_degrees(d_coord, h_coord, a_coord)
                    if theta <= MIN_DONOR_H_ACCEPTOR_ANGLE:
                        continue

                    antecedent = find_antecedent(acceptor)
                    if antecedent is None:
                        phi = None
                        gamma = None
                        note = "antecedent not found; phi/gamma skipped"
                    else:
                        ant_coord = antecedent.get_coord()
                        phi = angle_degrees(d_coord, a_coord, ant_coord)
                        gamma = angle_degrees(h_coord, a_coord, ant_coord)
                        note = ""
                        if phi <= MIN_DONOR_ACCEPTOR_ANTECEDENT_ANGLE:
                            continue
                        if gamma <= MIN_H_ACCEPTOR_ANTECEDENT_ANGLE:
                            continue

                    bonds.append((donor, h, acceptor, d_dist, theta, phi, gamma, note))

    check_pairs(donors_a, acceptors_b)
    check_pairs(donors_b, acceptors_a)
    return bonds


def is_salt_donor(atom, residue, is_n_terminus):
    key = (residue.get_resname(), atom.get_name())
    if key in SALT_BRIDGE_DONOR_ATOMS:
        return True
    if is_n_terminus and atom.get_name() == "N":
        return True
    return False


def is_salt_acceptor(atom, residue, is_c_terminus):
    key = (residue.get_resname(), atom.get_name())
    if key in SALT_BRIDGE_ACCEPTOR_ATOMS:
        return True
    if is_c_terminus and atom.get_name() in ("O", "OXT"):
        return True
    return False


def find_salt_bridges(chain_a_residues, chain_b_residues):
    """chain_a_residues / chain_b_residues: lists of standard-amino-acid
    Residue objects, IN ORDER, for each chain (needed to flag the first/
    last residue as N-/C-terminus)."""
    bridges = []

    def collect(residues, role):  # role = "donor" or "acceptor"
        results = []
        for i, res in enumerate(residues):
            is_first = (i == 0)
            is_last = (i == len(residues) - 1)
            for atom in res:
                if role == "donor" and is_salt_donor(atom, res, is_first):
                    results.append(atom)
                if role == "acceptor" and is_salt_acceptor(atom, res, is_last):
                    results.append(atom)
        return results

    donors_a = collect(chain_a_residues, "donor")
    acceptors_b = collect(chain_b_residues, "acceptor")
    donors_b = collect(chain_b_residues, "donor")
    acceptors_a = collect(chain_a_residues, "acceptor")

    def check_pairs(donors, acceptors):
        for d in donors:
            for a in acceptors:
                dist = np.linalg.norm(d.get_coord() - a.get_coord())
                if dist <= SALT_BRIDGE_MAX_DIST:
                    bridges.append((d, a, dist))

    check_pairs(donors_a, acceptors_b)
    check_pairs(donors_b, acceptors_a)
    return bridges


def analyze_interface(pdb_path, chain_a_ids, chain_b_ids, structure_id="X"):
    """Top-level function: load a (hydrogenated) PDB file and count
    hydrogen bonds and salt bridges between two named sides of an
    interface. Each side can be a single chain id ("A") or multiple
    chains that together form one logical protein (["E","F","G"] or
    the string "E,F,G"), as happens when a PDB file splits one protein
    across several chain letters."""
    structure = load_structure(pdb_path, structure_id)
    model = structure[0]

    atoms_a = get_chain_protein_atoms(model, chain_a_ids)
    atoms_b = get_chain_protein_atoms(model, chain_b_ids)

    residues_a = get_chain_protein_residues(model, chain_a_ids)
    residues_b = get_chain_protein_residues(model, chain_b_ids)

    hbonds = find_hydrogen_bonds(atoms_a, atoms_b)
    salt_bridges = find_salt_bridges(residues_a, residues_b)

    a_label = ",".join(_normalize_chain_ids(chain_a_ids))
    b_label = ",".join(_normalize_chain_ids(chain_b_ids))

    return {
        "pdb": structure_id,
        "chains": f"{a_label}-{b_label}",
        "num_hbonds": len(hbonds),
        "num_salt_bridges": len(salt_bridges),
        "num_sb_residue_pairs": len({(d.get_parent().get_full_id(), a.get_parent().get_full_id())
                                     for d, a, _ in salt_bridges}),
        "hbond_details": hbonds,
        "salt_bridge_details": salt_bridges,
    }


def append_to_csv(csv_path, result, protein_name):
    """Append one row of results to a CSV file, creating it with a header
    if it doesn't exist yet. Columns match the spreadsheet layout used
    for comparison against the paper's Table II."""
    import csv
    import os

    file_exists = os.path.isfile(csv_path)
    with open(csv_path, "a", newline="") as f:
        writer = csv.writer(f)
        if not file_exists:
            writer.writerow(["Protein Interface", "Chains", "My Hb (code)", "My Sb (code)"])
        writer.writerow([protein_name, result["chains"], result["num_hbonds"], result["num_salt_bridges"]])
    print(f"Appended row to {csv_path}")


if __name__ == "__main__":
    import sys
    args = sys.argv[1:]
    csv_path = None
    protein_name = None
    if "--csv" in args:
        idx = args.index("--csv")
        csv_path = args[idx + 1]
        del args[idx:idx + 2]
    if "--details" in args:
        args.remove("--details")
    if "--name" in args:
        idx = args.index("--name")
        protein_name = args[idx + 1]
        del args[idx:idx + 2]

    if len(args) != 3:
        print("Usage: python hbond_detector.py <pdb_file_with_hydrogens> <chainsA> <chainsB> "
              "[--csv results.csv] [--name 1gma]")
        print("  chainsA / chainsB can be a single letter (A) or comma-separated (E,F,G)")
        sys.exit(1)

    pdb_path, chain_a, chain_b = args
    result = analyze_interface(pdb_path, chain_a, chain_b)
    print(f"PDB: {pdb_path}  Chains: {result['chains']}")
    print(f"Hydrogen bonds found: {result['num_hbonds']}")
    print(f"Salt bridges found:   {result['num_salt_bridges']} (charged atom pairs)")
    print(f"  = {result['num_sb_residue_pairs']} unique residue pairs")

    if "--details" in sys.argv:
        print("\nH-bond list: donor | hydrogen | acceptor | d(A) | theta | phi | gamma | note")
        for don, h, acc, dist, th, ph, ga, note in result["hbond_details"]:
            f = lambda a: f"{a.get_parent().get_resname()}{a.get_parent().get_id()[1]}{a.get_parent().get_parent().id}:{a.get_name()}"
            print(f"{f(don)} | {h.get_name()} | {f(acc)} | {dist:.2f} | {th:.0f} | "
                  f"{'' if ph is None else format(ph, '.0f')} | {'' if ga is None else format(ga, '.0f')} | {note}")
        print("\nSalt-bridge pairs:")
        for item in result["salt_bridge_details"]:
            print("  ", item)

    if csv_path:
        name = protein_name or pdb_path
        append_to_csv(csv_path, result, name)
