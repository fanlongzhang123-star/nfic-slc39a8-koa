"""Driver for the second MD replicas: copy the built systems, run 20 ns each.

The four original runs are kept untouched; replicas live in `results/md/systems/<name>_R2`.
Order: the three ligand complexes first (they carry the claim), then the apo system.
"""
import os
import shutil
import subprocess
import sys
import time

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SYSROOT = os.path.join(ROOT, "results", "md", "systems")
PY = sys.executable

JOBS = [
    ("TasquinimodFL", 20261211),
    ("MeloxicamFL", 20261212),
    ("DeferasiroxFL", 20261213),
    ("ApoFL", 20261214),
]
NS = 20.0
COPY = ["system.xml", "topology.pdb", "atoms.json", "build.json", "equil.chk"]


def prepare(src_name):
    src = os.path.join(SYSROOT, src_name)
    dst = os.path.join(SYSROOT, src_name + "_R2")
    os.makedirs(dst, exist_ok=True)
    for f in COPY:
        s, d = os.path.join(src, f), os.path.join(dst, f)
        if not os.path.exists(d):
            shutil.copy2(s, d)
            print(f"[prepare] {src_name}: copied {f}", flush=True)
    return dst


def main():
    t_start = time.time()
    for src_name, seed in JOBS:
        dst = prepare(src_name)
        if os.path.exists(os.path.join(dst, "production_progress.json")):
            import json
            prog = json.load(open(os.path.join(dst, "production_progress.json")))
            if prog.get("completed_ns", 0) >= NS - 1e-6:
                print(f"[driver] {src_name}_R2 already complete, skipping", flush=True)
                continue
        print(f"\n=== replica {src_name}_R2 (seed {seed}) ===", flush=True)
        cmd = [PY, os.path.join(ROOT, "scripts", "stage7l_replica_run.py"),
               "--name", src_name + "_R2", "--ns", str(NS), "--seed", str(seed)]
        rc = subprocess.call(cmd)
        print(f"[driver] {src_name}_R2 finished rc={rc} "
              f"({(time.time()-t_start)/3600:.1f} h elapsed)", flush=True)
    print("[driver] all replicas done", flush=True)


if __name__ == "__main__":
    main()
