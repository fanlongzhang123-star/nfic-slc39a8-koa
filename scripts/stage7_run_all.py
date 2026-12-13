"""Stage 7 driver — equilibrate and run production for all four membrane systems.

Run as a background job:
    python stage7_run_all.py --ns 10

Resumable: equilibration is skipped when equil.chk exists; production appends to
the same DCD and restarts from equil.chk, so re-running extends the trajectory
from the equilibrated state rather than corrupting it.
"""
import os
import sys
import json
import time
import argparse

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "scripts"))

import stage7_md_run as R

SYSROOT = os.path.join(ROOT, "results", "md", "systems")
ORDER = ["ApoFL", "TasquinimodFL", "MeloxicamFL", "DeferasiroxFL"]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ns", type=float, default=10.0)
    ap.add_argument("--only", default=None)
    ap.add_argument("--names", default=None,
                    help="comma-separated subset, e.g. TasquinimodFL,MeloxicamFL")
    a = ap.parse_args()
    if a.only:
        names = [a.only]
    elif a.names:
        names = [n.strip() for n in a.names.split(",") if n.strip()]
    else:
        names = ORDER

    log = os.path.join(ROOT, "results", "md", "driver.log")
    logf = open(log, "a", buffering=1)

    def say(msg):
        print(msg, flush=True)
        logf.write(f"{time.strftime('%Y-%m-%d %H:%M:%S')}  {msg}\n")

    say(f"=== driver start: target {a.ns} ns/system, order={names} ===")
    for name in names:
        d = os.path.join(SYSROOT, name)
        say(f"--- {name} ---")
        if not os.path.exists(os.path.join(d, "equil.chk")):
            for stage, steps, k, baro, dt in R.STAGES:
                R.run_stage(name, stage, steps, k, baro, dt)
        else:
            say(f"{name}: equilibration already complete, skipping")
        try:
            R.production(name, a.ns)
        except Exception as exc:
            say(f"{name}: production FAILED -> {exc}")
            continue
    say("=== driver finished ===")


if __name__ == "__main__":
    main()
