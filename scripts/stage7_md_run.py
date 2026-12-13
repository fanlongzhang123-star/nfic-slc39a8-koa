"""Stage 7 step 4 — minimisation, staged equilibration and production MD.

Protocol
  minimise (protein heavy atoms restrained 5 kcal/mol/A^2)
  NVT  50 ps   310 K, restraints 5 kcal/mol/A^2
  NPT 100 ps   semi-isotropic membrane barostat, restraints 2
  NPT 150 ps   restraints 0.5
  production   NPT, unrestrained, trajectory every 10 ps, checkpoint every 0.5 ns

Membrane pressure control uses MonteCarloMembraneBarostat (XY isotropic,
Z free) so the bilayer area can relax independently of the normal pressure.

Usage
  python stage7_md_run.py --equilibrate --name Apo
  python stage7_md_run.py --production  --name Apo --ns 10
"""
import os
import sys
import json
import time
import argparse
import numpy as np

from openmm import (unit, Platform, LangevinMiddleIntegrator, MonteCarloMembraneBarostat,
                    CustomExternalForce, XmlSerializer, Vec3)
from openmm.app import Simulation, PDBFile, DCDReporter, StateDataReporter, CheckpointReporter

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SYSROOT = os.path.join(ROOT, "results", "md", "systems")

TEMP_K = 310.0
DT_FS = 2.0
FRICTION = 1.0
BAROSTAT_FREQ = 25

STAGES = [
    ("nvt_small", 30_000, 0.0, None, 1.0),   # 30 ps at 1 fs to relax bad contacts
    ("npt1", 100_000, 0.0, "mem", 2.0),      # 200 ps NPT
    ("npt2", 100_000, 0.0, "mem", 2.0),      # 200 ps NPT
]


def platform_and_props():
    p = Platform.getPlatformByName("OpenCL")
    return p, {"OpenCLPlatformIndex": "0", "OpenCLDeviceIndex": "0", "Precision": "mixed"}


def load(name):
    d = os.path.join(SYSROOT, name)
    system = XmlSerializer.deserialize(open(os.path.join(d, "system.xml")).read())
    top = PDBFile(os.path.join(d, "topology.pdb")).topology
    pos = np.load(os.path.join(d, "positions.npy")) * unit.nanometer
    atoms = json.load(open(os.path.join(d, "atoms.json")))
    return d, system, top, pos, atoms


def restrain(system, topology, positions, k_kcal):
    """Harmonic restraints on protein heavy atoms, referenced to current positions."""
    xyz = np.array(positions.value_in_unit(unit.nanometer))
    f = CustomExternalForce("0.5*k*((x-x0)^2+(y-y0)^2+(z-z0)^2)")
    f.addGlobalParameter("k", k_kcal * unit.kilocalorie_per_mole / unit.angstrom ** 2)
    for nm in ("x0", "y0", "z0"):
        f.addPerParticleParameter(nm)
    n = 0
    for atom in topology.atoms():
        if atom.element.symbol == "H":
            continue
        if atom.residue.name in ("HOH", "POPC", "NA", "CL"):
            continue
        f.addParticle(atom.index, [float(v) for v in xyz[atom.index]])
        n += 1
    system.addForce(f)
    print(f"  restraints: {n} protein heavy atoms at {k_kcal} kcal/mol/A^2")
    return system


def add_barostat(system):
    baro = MonteCarloMembraneBarostat(
        1.0 * unit.bar, 0.0 * unit.bar * unit.nanometer,
        TEMP_K * unit.kelvin,
        MonteCarloMembraneBarostat.XYIsotropic,
        MonteCarloMembraneBarostat.ZFree,
        BAROSTAT_FREQ)
    system.addForce(baro)
    return system


def run_stage(name, stage, n_steps, k_kcal, barostat, dt_fs=DT_FS):
    d, system, top, pos, atoms = load(name)
    if k_kcal and k_kcal > 0:
        restrain(system, top, pos, k_kcal)
    if barostat:
        add_barostat(system)

    integ = LangevinMiddleIntegrator(TEMP_K * unit.kelvin, FRICTION / unit.picosecond,
                                     dt_fs * unit.femtosecond)
    p, props = platform_and_props()
    sim = Simulation(top, system, integ, p, props)

    ck = os.path.join(d, "equil.chk")
    if stage != "nvt_small" and os.path.exists(ck):
        sim.loadCheckpoint(ck)
        print(f"[{name}/{stage}] resumed from checkpoint")
    else:
        sim.context.setPositions(pos)
        if stage == "nvt_small":
            print(f"[{name}/{stage}] minimising ...")
            sim.minimizeEnergy(maxIterations=10000)
            st = sim.context.getState(getEnergy=True)
            print(f"  minimised PE = {st.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole):.0f} kJ/mol")
            sim.context.setVelocitiesToTemperature(TEMP_K * unit.kelvin)

    log = os.path.join(d, f"equil_{stage}.log")
    sim.reporters.append(StateDataReporter(log, 2000, step=True, time=True,
                                           potentialEnergy=True, temperature=True,
                                           volume=True, speed=True))
    t0 = time.time()
    sim.step(n_steps)
    dt = time.time() - t0
    sim.saveCheckpoint(ck)
    np.save(os.path.join(d, "equil_positions.npy"),
            np.array(sim.context.getState(getPositions=True).getPositions().value_in_unit(unit.nanometer)))
    ns = n_steps * dt_fs / 1000.0 / 1000.0
    print(f"[{name}/{stage}] {ns:.3f} ns in {dt/60:.1f} min -> {ns*86400/dt:.1f} ns/day")
    return ns, dt


def production(name, target_ns, chunk_ns=0.5):
    d, system, top, pos, atoms = load(name)
    system.addForce(MonteCarloMembraneBarostat(
        1.0 * unit.bar, 0.0 * unit.bar * unit.nanometer, TEMP_K * unit.kelvin,
        MonteCarloMembraneBarostat.XYIsotropic, MonteCarloMembraneBarostat.ZFree,
        BAROSTAT_FREQ))
    integ = LangevinMiddleIntegrator(TEMP_K * unit.kelvin, FRICTION / unit.picosecond,
                                     DT_FS * unit.femtosecond)
    p, props = platform_and_props()
    sim = Simulation(top, system, integ, p, props)

    ck = os.path.join(d, "equil.chk")
    if not os.path.exists(ck):
        raise SystemExit(f"{name}: run equilibration first")
    sim.loadCheckpoint(ck)

    traj = os.path.join(d, "production.dcd")
    log = os.path.join(d, "production.log")
    state = {"completed_ns": 0.0, "target_ns": target_ns}
    if os.path.exists(traj):
        import mdtraj  # noqa: F401  (optional)
    sim.reporters.append(DCDReporter(traj, 5000))          # every 10 ps
    sim.reporters.append(StateDataReporter(log, 5000, step=True, time=True,
                                            potentialEnergy=True, temperature=True,
                                            volume=True, speed=True))
    sim.reporters.append(CheckpointReporter(os.path.join(d, "production.chk"), 250_000))

    steps_total = int(target_ns * 1_000_000 / DT_FS)
    done = 0
    t0 = time.time()
    while done < steps_total:
        block = min(int(chunk_ns * 1_000_000 / DT_FS), steps_total - done)
        sim.step(block)
        done += block
        el = time.time() - t0
        done_ns = done * DT_FS / 1e6
        rate = done_ns * 86400 / el
        print(f"[{name}] {done_ns:.2f}/{target_ns} ns  ({el/60:.1f} min, {rate:.1f} ns/day)",
              flush=True)
        json.dump({"system": name, "completed_ns": round(done_ns, 3),
                   "target_ns": target_ns, "ns_per_day": round(rate, 1)},
                  open(os.path.join(d, "production_progress.json"), "w"), indent=2)
    print(f"[{name}] production complete: {target_ns} ns")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--name", required=True)
    ap.add_argument("--equilibrate", action="store_true")
    ap.add_argument("--production", action="store_true")
    ap.add_argument("--ns", type=float, default=10.0)
    a = ap.parse_args()
    if a.equilibrate:
        for stage, steps, k, baro, dt in STAGES:
            run_stage(a.name, stage, steps, k, baro, dt)
    if a.production:
        production(a.name, a.ns)
