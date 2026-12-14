"""
preprocess_pdb.py

Strips a raw PDB file (BEFORE hydrogens are added) down to just the two
chain groups that form the interface being studied, removing everything
else: other chains, waters, ligands, and any other HETATM records. This
is the "clean" file to hand to the MolProbity web form (molprobity.
biochem.duke.edu), since a smaller, cleaner file is faster to process
there and avoids MolProbity trying to protonate irrelevant molecules
(cofactors, crystallization additives, etc.) that were showing up as
warnings in the PDB2PQR logs.

Usage:
    python preprocess_pdb.py <input.pdb> <chainsA> <chainsB> <output.pdb>

Examples:
    python preprocess_pdb.py 1gma.pdb A B 1gma_clean.pdb
    python preprocess_pdb.py 1cho.pdb E,F,G I 1cho_clean.pdb
"""

import os
import sys
from Bio.PDB import PDBParser, PDBIO, Select
from Bio.PDB.Polypeptide import is_aa


# PDB2PQR cannot rebuild a residue missing any of these backbone atoms; it
# stops with "Too few atoms present to reconstruct or cap residue ...".
BACKBONE_ATOMS = ("N", "CA", "C")

# Residues of unknown identity (UNK) have no PDB2PQR parameters and would be
# dropped. When True, an UNK residue with a full backbone is kept as alanine
# (N, CA, C, O, CB only), so its main-chain H-bonds can still be counted.
# Side-chain H-bonds of these residues are lost. Set to False to drop them.
UNK_AS_ALA = True
ALA_ATOMS = ("N", "CA", "C", "O", "CB", "OXT")


def _has_backbone(residue):
    return all(name in residue for name in BACKBONE_ATOMS)


def _label(residue, chain_id):
    return f"{residue.get_resname()} {chain_id} {residue.id[1]}{residue.id[2].strip()}"


def _unk_to_ala(residue):
    """Turn an UNK residue into a truncated alanine, in place."""
    for atom in list(residue):
        if atom.get_id() not in ALA_ATOMS:
            residue.detach_child(atom.get_id())
    residue.resname = "ALA"
    chain = residue.get_parent()
    new_id = (" ", residue.id[1], residue.id[2])
    if residue.id != new_id and new_id not in chain:
        residue.id = new_id  # write as ATOM, not HETATM


def _select_residues(chain, log):
    """Return the residues of one chain that PDB2PQR can process."""
    kept = []
    for r in chain:
        name = r.get_resname()
        if name == "UNK" and UNK_AS_ALA and _has_backbone(r):
            log.append(f"    kept {_label(r, chain.id)} as ALA (unknown residue; side chain removed)")
            _unk_to_ala(r)
        if not is_aa(r, standard=True):
            if name == "UNK":
                log.append(f"    dropped {_label(r, chain.id)} (unknown residue)")
            continue
        if not _has_backbone(r):
            missing = " ".join(a for a in BACKBONE_ATOMS if a not in r)
            log.append(f"    dropped {_label(r, chain.id)} (missing backbone: {missing})")
            continue
        kept.append(r)
    # PDB2PQR crashes ("'NoneType' object has no attribute 'coords'") when a
    # chain starts with a proline that is missing its ring atoms CG/CD.
    while kept and kept[0].get_resname() == "PRO" and not ("CG" in kept[0] and "CD" in kept[0]):
        log.append(f"    dropped {_label(kept[0], chain.id)} (N-terminal proline missing ring atoms)")
        kept.pop(0)
    return kept


def _normalize_chain_ids(chain_ids):
    if isinstance(chain_ids, (list, tuple)):
        return list(chain_ids)
    return [c.strip() for c in str(chain_ids).split(",") if c.strip()]


class InterfaceChainsSelect(Select):
    """Keeps only standard amino acid residues from the chosen chains.
    Drops every other chain, all waters, and all other HETATM records
    (ligands, metal ions, crystallization additives, etc.)."""

    _chosen_alt = None

    def __init__(self, keep_chain_ids, keep_residues):
        self._chosen_alt = {}
        self.keep_chain_ids = set(keep_chain_ids)
        self.keep_residues = {id(r) for r in keep_residues}

    def accept_chain(self, chain):
        return chain.id in self.keep_chain_ids

    def accept_atom(self, atom):
        # Strip any existing hydrogens; PDB2PQR puts a consistent set back on later.
        el = (atom.element or atom.get_name()[0]).strip().upper()
        if el in ("H", "D"):
            return False
        # Alternate conformations (altlocs): keep only the first one, so PDB2PQR sees one
        # complete copy of each residue. Without this, PDB2PQR reports "gap in structure".
        alt = atom.get_altloc()
        if alt not in (" ", ""):
            res = atom.get_parent()
            key = res.get_full_id()
            if key not in self._chosen_alt:       # decide once per residue, before any change
                self._chosen_alt[key] = sorted({a.get_altloc() for a in res.get_unpacked_list()
                                                if a.get_altloc() not in (" ", "")})[0]
            if alt != self._chosen_alt[key]:
                return False
            atom.set_altloc(" ")
        return True

    def accept_residue(self, residue):
        # is_aa(standard=True) excludes waters, ligands, modified residues,
        # and anything else that isn't one of the 20 standard amino acids.
        # Residues PDB2PQR cannot process (see _select_residues) are dropped too.
        return id(residue) in self.keep_residues


def preprocess(input_pdb, chain_a_ids, chain_b_ids, output_pdb):
    all_chains = _normalize_chain_ids(chain_a_ids) + _normalize_chain_ids(chain_b_ids)

    parser = PDBParser(QUIET=True)
    structure = parser.get_structure("input", input_pdb)
    model = structure[0]

    # Check the chains before writing anything. A missing or empty chain
    # used to be only a printed warning (hidden in batch runs), which then
    # surfaced later as a bare KeyError such as 'G'.
    kept_residue_count = 0
    keep_residues = []
    for cid in all_chains:
        if cid not in model:
            present = ",".join(c.id for c in model) or "none"
            raise ValueError(
                f"chain '{cid}' not found in {os.path.basename(input_pdb)} "
                f"(chains present: {present})"
            )
        log = []
        kept = _select_residues(model[cid], log)
        if not kept:
            names = sorted({r.get_resname() for r in model[cid]})
            raise ValueError(
                f"chain '{cid}' in {os.path.basename(input_pdb)} has no amino acid "
                f"residues PDB2PQR can process (residue names: {', '.join(names)})"
            )
        keep_residues += kept
        kept_residue_count += len(kept)
        print(f"  chain {cid}: kept {len(kept)} standard amino acid residues")
        for line in log:
            print(line)

    io = PDBIO()
    io.set_structure(structure)
    io.save(output_pdb, select=InterfaceChainsSelect(all_chains, keep_residues))

    print(f"Wrote {output_pdb} ({kept_residue_count} total residues across chains {','.join(all_chains)})")


if __name__ == "__main__":
    if len(sys.argv) != 5:
        print("Usage: python preprocess_pdb.py <input.pdb> <chainsA> <chainsB> <output.pdb>")
        print("  chainsA / chainsB can be a single letter (A) or comma-separated (E,F,G)")
        sys.exit(1)
    preprocess(sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4])
