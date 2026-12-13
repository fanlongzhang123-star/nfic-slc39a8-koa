# -*- coding: utf-8 -*-
"""Report second-replica progress across all systems."""
import json
import os

ROOT = r"D:\dsh-fdsfhsdkf------dijfidh\ra_koa_study"
SYS = os.path.join(ROOT, "results", "md", "systems")
for name in ["TasquinimodFL_R2", "MeloxicamFL_R2", "DeferasiroxFL_R2", "ApoFL_R2"]:
    d = os.path.join(SYS, name)
    p = os.path.join(d, "production_progress.json")
    if os.path.exists(p):
        j = json.load(open(p))
        print(f"{name:20s} {j.get('completed_ns', 0):6.2f}/{j.get('target_ns', 20):.0f} ns "
              f"@ {j.get('ns_per_day', '?')} ns/day")
    else:
        print(f"{name:20s} not started")
