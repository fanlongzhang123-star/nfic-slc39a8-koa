"""Stage 7 step 3 — energy minimisation, staged equilibration and throughput benchmarking.

Protocol (per system)
  1. Minimise (protein heavy atoms restrained, 5 kcal/mol/A^2)
  2. NVT 100 ps @ 310 K, protein heavy atoms restrained 5 kcal/mol/A^2
  3. NPT 250 ps, restraints ramped 5 -> 1 kcal/mol/A^2, semi-isotropic barostat
  4. NPT 250 ps, restraints 1 -> 0.2
  5. Production checkpoint handed over to stage7_md_production.py

`--benchmark N` runs N unrestrained steps and reports ns/day so the achievable
production length can be estimated before committing GPU time.
"""
import os
import sys
import json
import time
import pickle
import argparse
import numpy as np

from openmm import unit, Platform, LangevinMiddleIntegrator, MonteCarloBarostat, XmlSerializer
from openmm.app import Simulation, PDBFile, CheckpointReporter, StateDataReporter

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
MDROOT = os.path.join(ROOT, "results", "md")
SYSROOT = os.path.join(MDROOT, "systems")

TEMP_K = 310.0
FRICTION = 1.0
DT_FS = 2.0


def platform_for(gpu_index=0):
    try:
        p = Platform.getPlatformByName("OpenCL")
        return p, {"OpenCLPlatformIndex": "0", "OpenCLDeviceIndex": str(gpu_index), "Precision": "mixed"}
    except Exception:
        return Platform.getPlatformByName("CPU"), {}


def load_system(name):
    d = os.path.join(SYSROOT, name)
    with open(os.path.join(d, "system.xml")) as f:
        system = XmlSerializer.deserialize(f.read())
    top = PDBFile(os.path.join(d, "topology.pdb")).topology
    pos = np.load(os.path.join(d, "positions.npy")) * unit.nanometer
    return d, system, top, pos


def heavy_atom_restraints(topology, system, k_kcal):
    """Harmonic positional restraints on protein heavy atoms only."""
    from openmm import CustomExternalForce
    if k_kcal <= 0:
        return None
    k = k_kcal * unit.kilocalorie_per_mole / unit.angstrom ** 2
    f = CustomExternalForce("0.5*k*((x-x0)^2+(y-y0)^2+(z-z0)^2)")
    f.addGlobalParameter("k", k)
    f.addPerParticleParameter("x0")
    f.addPerParticleParameter("y0")
    f.addPerParticleParameter("z0")
    idx = []
    for atom in topology.atoms():
        if atom.element is not None and atom.element.symbol != "H" and atom.residue.name not in ("HOH", "NA", "CL"):
            if atom.residue.name not in ("POPC", "POP", "PC", "OL", "PA"):
                f.addParticle(atom.index, [0, 0, 0])
                idx.append(atom.index)
    return f, idx


def benchmark(name, n_steps=2000):
    d, system, top, pos = load_system(name)
    integ = LangevinMiddleIntegrator(TEMP_K * unit.kelvin, FRICTION / unit.picosecond, DT_FS * unit.femtosecond)
    p, props = platform_for()
    sim = Simulation(top, system, integ, p, props)
    sim.context.setPositions(pos)
    print(f"[{name}] platform={p.getName()} props={props} atoms={system.getNumParticles()}")
    sim.minimizeEnergy(maxIterations=200)
    sim.context.setVelocitiesToTemperature(TEMP_K * unit.kelvin)
    # warm-up so JIT / autotuning completes before timing
    sim.step(200)
    t0 = time.time()
    sim.step(n_steps)
    dt_wall = time.time() - t0
    sim_steps_per_s = n_steps / dt_wall
    ps_per_s = sim_steps_per_s * DT_FS / 1000.0
    ns_per_day = ps_per_s * 86400 / 1000.0
    print(f"[{name}] {n_steps} steps in {dt_wall:.1f}s -> {ps_per_s*1000:.1f} fs/s "
          f"= {ns_per_day:.1f} ns/day")
    return ns_per_day


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--name", default="Apo")
    ap.add_argument("--benchmark", type=int, default=0)
    a = ap.parse_args()
    if a.benchmark:
        nd = benchmark(a.name, a.benchmark)
        json.dump({"system": a.name, "ns_per_day": round(nd, 2)},
                  open(os.path.join(SYSROOT, a.name, "benchmark.json"), "w"), indent=2)
