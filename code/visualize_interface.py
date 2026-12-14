"""
visualize_interface.py

A lightweight, ChimeraX-style 3D viewer for the hydrogen bonds and salt
bridges found by hbond_detector.py. Instead of rendering every atom
(which is cluttered and slow for a real protein), it draws:
  - each chain's backbone as a simple connect-the-CA-atoms trace line
  - a marker at every atom that is part of a detected bond
  - a dashed line for each hydrogen bond, labeled with its distance
  - a solid line for each salt bridge, labeled with its distance

Requires matplotlib (pip install matplotlib) in addition to the
packages hbond_detector.py already needs (biopython, numpy).

Usage:
    python visualize_interface.py <pdb_file_with_hydrogens> <chainsA> <chainsB> [--save output.png]

Examples:
    python visualize_interface.py 1gma_h.pdb A B
    python visualize_interface.py 1cho_h.pdb E,F,G I --save 1cho_bonds.png
"""

import sys
import numpy as np
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d import Axes3D  # noqa: F401 (registers 3D projection)

from hbond_detector import (
    load_structure,
    get_chain_protein_atoms,
    get_chain_protein_residues,
    find_hydrogen_bonds,
    find_salt_bridges,
    _normalize_chain_ids,
)

CHAIN_COLORS = ["#2b6cb0", "#c05621", "#2f855a", "#805ad5", "#b83280", "#718096"]


def backbone_trace(model, chain_ids):
    """Return an (N,3) array of CA atom coordinates, in residue order,
    across one or more chains -- used to draw a simplified backbone line."""
    chain_ids = _normalize_chain_ids(chain_ids)
    coords = []
    for cid in chain_ids:
        for residue in model[cid]:
            if "CA" in residue:
                coords.append(residue["CA"].get_coord())
    return np.array(coords)


def visualize(pdb_path, chain_a_ids, chain_b_ids, structure_id="X", save_path=None):
    structure = load_structure(pdb_path, structure_id)
    model = structure[0]

    atoms_a = get_chain_protein_atoms(model, chain_a_ids)
    atoms_b = get_chain_protein_atoms(model, chain_b_ids)
    residues_a = get_chain_protein_residues(model, chain_a_ids)
    residues_b = get_chain_protein_residues(model, chain_b_ids)

    hbonds = find_hydrogen_bonds(atoms_a, atoms_b)
    salt_bridges = find_salt_bridges(residues_a, residues_b)

    fig = plt.figure(figsize=(10, 8))
    ax = fig.add_subplot(111, projection="3d")

    # Backbone traces, one color per side
    trace_a = backbone_trace(model, chain_a_ids)
    trace_b = backbone_trace(model, chain_b_ids)
    a_label = ",".join(_normalize_chain_ids(chain_a_ids))
    b_label = ",".join(_normalize_chain_ids(chain_b_ids))
    if len(trace_a):
        ax.plot(trace_a[:, 0], trace_a[:, 1], trace_a[:, 2],
                color=CHAIN_COLORS[0], linewidth=1.2, alpha=0.6, label=f"Chain {a_label} backbone")
    if len(trace_b):
        ax.plot(trace_b[:, 0], trace_b[:, 1], trace_b[:, 2],
                color=CHAIN_COLORS[1], linewidth=1.2, alpha=0.6, label=f"Chain {b_label} backbone")

    # Hydrogen bonds: dashed grey-blue lines between donor heavy atom and acceptor
    hbond_label_added = False
    for donor, h, acceptor, dist, theta, phi, gamma, note in hbonds:
        d, a = donor.get_coord(), acceptor.get_coord()
        ax.plot([d[0], a[0]], [d[1], a[1]], [d[2], a[2]],
                linestyle="--", color="#3182ce", linewidth=1.8,
                label="Hydrogen bond" if not hbond_label_added else None)
        hbond_label_added = True
        ax.scatter(*d, color="#3182ce", s=25)
        ax.scatter(*a, color="#3182ce", s=25)
        midpoint = (d + a) / 2
        ax.text(*midpoint, f"{dist:.2f}\u00c5", fontsize=7, color="#2c5282")

    # Salt bridges: solid red-orange lines
    salt_label_added = False
    for donor, acceptor, dist in salt_bridges:
        d, a = donor.get_coord(), acceptor.get_coord()
        ax.plot([d[0], a[0]], [d[1], a[1]], [d[2], a[2]],
                linestyle="-", color="#dd6b20", linewidth=2.2,
                label="Salt bridge" if not salt_label_added else None)
        salt_label_added = True
        ax.scatter(*d, color="#dd6b20", s=35, marker="^")
        ax.scatter(*a, color="#dd6b20", s=35, marker="^")
        midpoint = (d + a) / 2
        ax.text(*midpoint, f"{dist:.2f}\u00c5", fontsize=7, color="#9c4221")

    ax.set_title(
        f"{structure_id}: {a_label} \u2013 {b_label}\n"
        f"{len(hbonds)} hydrogen bond(s), {len(salt_bridges)} salt bridge(s)"
    )
    ax.set_xlabel("X (\u00c5)")
    ax.set_ylabel("Y (\u00c5)")
    ax.set_zlabel("Z (\u00c5)")
    ax.legend(loc="upper left", fontsize=8)
    plt.tight_layout()

    if save_path:
        plt.savefig(save_path, dpi=150)
        print(f"Saved figure to {save_path}")
    else:
        plt.show()

    return {"num_hbonds": len(hbonds), "num_salt_bridges": len(salt_bridges)}


if __name__ == "__main__":
    if len(sys.argv) < 4:
        print("Usage: python visualize_interface.py <pdb_file_with_hydrogens> <chainsA> <chainsB> [--save output.png]")
        sys.exit(1)
    pdb_path, chain_a, chain_b = sys.argv[1], sys.argv[2], sys.argv[3]
    save_path = None
    if "--save" in sys.argv:
        idx = sys.argv.index("--save")
        save_path = sys.argv[idx + 1]
    visualize(pdb_path, chain_a, chain_b, structure_id=pdb_path, save_path=save_path)
