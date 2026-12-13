"""Stage 7l — second replica of a membrane system.

Starts from the stored equilibration checkpoint but re-draws velocities at 310 K with
an explicit seed, so the replica is independent of the first trajectory while sharing
the identical built system, force field and barostat.

Usage:
  python stage7l_replica_run.py --name TasquinimodFL_R2 --ns 20 --seed 20261211
"""
import os
import sys
import json
import time
import argparse
import numpy as np

from openmm import (unit, Platform, LangevinMiddleIntegrator, MonteCarloMembraneBarostat,
                    XmlSerializer)
from openmm.app import Simulation, PDBFile, DCDReporter, StateDataReporter, CheckpointReporter

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SYSROOT = os.path.join(ROOT, "results", "md", "systems")

TEMP_K = 310.0
DT_FS = 2.0
FRICTION = 1.0
BAROSTAT_FREQ = 25


def platform_and_props():
    p = Platform.getPlatformByName("OpenCL")
    return p, {"OpenCLPlatformIndex": "0", "OpenCLDeviceIndex": "0", "Precision": "mixed"}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--name", required=True)
    ap.add_argument("--ns", type=float, default=20.0)
    ap.add_argument("--seed", type=int, default=20261211)
    ap.add_argument("--chunk-ns", type=float, default=0.5)
    a = ap.parse_args()

    d = os.path.join(SYSROOT, a.name)
    system = XmlSerializer.deserialize(open(os.path.join(d, "system.xml")).read())
    top = PDBFile(os.path.join(d, "topology.pdb")).topology

    system.addForce(MonteCarloMembraneBarostat(
        1.0 * unit.bar, 0.0 * unit.bar * unit.nanometer, TEMP_K * unit.kelvin,
        MonteCarloMembraneBarostat.XYIsotropic, MonteCarloMembraneBarostat.ZFree,
        BAROSTAT_FREQ))
    integ = LangevinMiddleIntegrator(TEMP_K * unit.kelvin, FRICTION / unit.picosecond,
                                     DT_FS * unit.femtosecond)
    # this OpenMM build has no seed argument on the constructor; seed the integrator
    integ.setRandomNumberSeed(a.seed)
    p, props = platform_and_props()
    sim = Simulation(top, system, integ, p, props)

    ck = os.path.join(d, "equil.chk")
    if not os.path.exists(ck):
        raise SystemExit(f"{a.name}: equil.chk missing")
    sim.loadCheckpoint(ck)
    # fresh velocities -> independent replica (the checkpoint otherwise carries the
    # first trajectory's velocities)
    sim.context.setVelocitiesToTemperature(TEMP_K * unit.kelvin, a.seed)

    traj = os.path.join(d, "production.dcd")
    log = os.path.join(d, "production.log")
    sim.reporters.append(DCDReporter(traj, 5000))
    sim.reporters.append(StateDataReporter(log, 5000, step=True, time=True,
                                           potentialEnergy=True, temperature=True,
                                           volume=True, speed=True))
    sim.reporters.append(CheckpointReporter(os.path.join(d, "production.chk"), 250_000))

    steps_total = int(a.ns * 1_000_000 / DT_FS)
    chunk = int(a.chunk_ns * 1_000_000 / DT_FS)
    done = 0
    t0 = time.time()
    while done < steps_total:
        block = min(chunk, steps_total - done)
        sim.step(block)
        done += block
        el = time.time() - t0
        done_ns = done * DT_FS / 1e6
        rate = done_ns * 86400 / el
        print(f"[{a.name}] {done_ns:.2f}/{a.ns} ns  ({el/60:.1f} min, {rate:.1f} ns/day)",
              flush=True)
        json.dump({"system": a.name, "seed": a.seed, "completed_ns": round(done_ns, 3),
                   "target_ns": a.ns, "ns_per_day": round(rate, 1)},
                  open(os.path.join(d, "production_progress.json"), "w"), indent=2)
    print(f"[{a.name}] production complete: {a.ns} ns")


if __name__ == "__main__":
    main()
