"""Stage 7 step 1 — receptor preparation for explicit-membrane MD.

Why this script exists
----------------------
`SLC39A8_TM_core.pdb` is a *single* chain carrying a 73-residue deletion
(224-296, the disordered intracellular loop that occluded the pore in docking).
Two problems must be fixed before any MD:

1. Read naively, OpenMM would create a covalent peptide bond across the deletion.
   We re-emit the receptor as two explicit chains (A: 126-223, B: 297-460).
2. The AlphaFold-derived coordinates carry no C-terminal OXT atom, so OpenMM
   cannot select the C-terminal residue template. PDBFixer adds OXT and the
   terminal hydrogens; we explicitly forbid rebuilding the deleted loop.

Outputs (results/md/): receptor_prepared.pdb, receptor_prepared.json
"""
import os
import json
import numpy as np

from openmm import unit
from openmm.app import PDBFile
from pdbfixer import PDBFixer

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RES = os.path.join(ROOT, "results")
SRC = os.path.join(RES, "docking", "SLC39A8_TM_core.pdb")
OUT = os.path.join(RES, "md")
os.makedirs(OUT, exist_ok=True)

GAP_FROM, GAP_TO = 223, 297


def split_at_gap(src, dst):
    """Write the receptor as two chains with a TER record across the deletion."""
    out, chain = [], "A"
    for line in open(src):
        rec = line[:6].strip()
        if rec == "ATOM":
            newchain = "A" if int(line[22:26]) <= GAP_FROM else "B"
            if newchain != chain:
                out.append("TER\n")
                chain = newchain
            out.append(line[:21] + newchain + line[22:])
        elif rec == "TER":
            continue
        elif rec == "END":
            out.append("TER\nEND\n")
    open(dst, "w").writelines(out)
    return dst


def radius_of_gyration(positions):
    xyz = np.array(positions.value_in_unit(unit.nanometer))
    xyz = xyz - xyz.mean(axis=0)
    return float(np.sqrt((xyz ** 2).sum(axis=1).mean()))


def main():
    raw = os.path.join(OUT, "receptor_2chain.pdb")
    split_at_gap(SRC, raw)

    fixer = PDBFixer(filename=raw)
    fixer.findMissingResidues()
    print(f"[fixer] auto-detected missing residue blocks: {len(fixer.missingResidues)}")
    # Never rebuild the deleted intracellular loop - it is absent by design.
    fixer.missingResidues = {}
    fixer.findNonstandardResidues()
    if fixer.nonstandardResidues:
        fixer.replaceNonstandardResidues()
    fixer.findMissingAtoms()
    n_missing = sum(len(v) for v in fixer.missingAtoms.values())
    print(f"[fixer] missing heavy atoms to add: {n_missing}")
    fixer.addMissingAtoms()
    fixer.addMissingHydrogens(7.4)

    top, pos = fixer.topology, fixer.positions
    n_chains = top.getNumChains()
    n_res = top.getNumResidues()
    print(f"[fixer] chains={n_chains} residues={n_res} atoms={top.getNumAtoms()}")

    assert n_chains == 2, f"expected 2 chains, got {n_chains}"
    assert n_res == 262, f"expected 262 residues (no loop rebuilt), got {n_res}"
    cross = [(a.residue.chain.id, b.residue.chain.id) for a, b in top.bonds()
             if a.residue.chain.id != b.residue.chain.id]
    assert not cross, f"inter-chain bonds present: {cross}"

    out_pdb = os.path.join(OUT, "receptor_prepared.pdb")
    with open(out_pdb, "w") as f:
        PDBFile.writeFile(top, pos, f)

    rg = radius_of_gyration(pos)
    n_oxt = sum(1 for r in top.residues() for a in r.atoms() if a.name == "OXT")
    diag = {
        "n_chains": n_chains,
        "n_residues": n_res,
        "n_atoms_with_H": top.getNumAtoms(),
        "n_OXT": n_oxt,
        "radius_of_gyration_nm": round(rg, 3),
        "deleted_loop": [224, 296],
        "protonation_pH": 7.4,
        "forcefield": "amber14-all.xml",
    }
    json.dump(diag, open(os.path.join(OUT, "receptor_prepared.json"), "w"), indent=2)
    print(json.dumps(diag, indent=2))


if __name__ == "__main__":
    main()
