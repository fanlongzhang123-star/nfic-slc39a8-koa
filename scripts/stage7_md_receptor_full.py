"""Stage 7 step 1b — prepare the FULL-LENGTH AlphaFold SLC39A8 model (460 aa).

The docking receptor deleted residues 224-296 because that loop occludes the pore
vestibule. For unrestrained MD the deletion is fatal: the two remaining segments
share no covalent link and dissociate within a nanosecond. This script prepares
the contiguous full-length model so the membrane behaviour can be sampled without
that artefact.

Output: results/md/receptor_full_prepared.pdb (+ .json)
"""
import os
import json
import numpy as np
from pdbfixer import PDBFixer
from openmm.app import PDBFile

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
MD = os.path.join(ROOT, "results", "md")
SRC = os.path.join(ROOT, "results", "option_a", "SLC39A8_Q9C0K1_AF.pdb")

fixer = PDBFixer(filename=SRC)
fixer.findMissingResidues()
print("missing residue blocks:", len(fixer.missingResidues))
fixer.missingResidues = {}
fixer.findNonstandardResidues()
if fixer.nonstandardResidues:
    fixer.replaceNonstandardResidues()
fixer.findMissingAtoms()
fixer.addMissingAtoms()
fixer.addMissingHydrogens(7.4)

top, pos = fixer.topology, fixer.positions
n_res = top.getNumResidues()
n_atoms = top.getNumAtoms()
print(f"full-length: residues={n_res} atoms={n_atoms} chains={top.getNumChains()}")

out = os.path.join(MD, "receptor_full_prepared.pdb")
with open(out, "w") as f:
    PDBFile.writeFile(top, pos, f)

xyz = np.array(pos.value_in_unit(__import__("openmm").unit.nanometer))
json.dump({
    "n_residues": n_res,
    "n_atoms": n_atoms,
    "n_chains": top.getNumChains(),
    "z_extent_nm": round(float(xyz[:, 2].max() - xyz[:, 2].min()), 2),
    "protonation_pH": 7.4,
}, open(os.path.join(MD, "receptor_full_prepared.json"), "w"), indent=2)
print("written", out)
