
import sys, os
sys.stdout.reconfigure(encoding="utf-8")
p = "scripts/stage9_multidonor_cartilage.py"
s = open(p, encoding="utf-8").read()
s = s.replace('fig, axes = plt.subplots(1, 4, figsize=(20, 4.6))',
              'fig, axes = plt.subplots(2, 2, figsize=(12.6, 10.4))\naxes = axes.ravel()')
s = s.replace('fig.tight_layout()', 'fig.tight_layout(h_pad=2.4, w_pad=2.6)')
open(p, "w", encoding="utf-8").write(s)
print("layout patched")
