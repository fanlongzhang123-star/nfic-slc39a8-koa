
import sys, urllib.request, re
sys.stdout.reconfigure(encoding="utf-8")
for gse in ["GSE104782","GSE169454","GSE152805"]:
    try:
        u="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=%s&targ=self&form=text&view=full" % gse
        t=urllib.request.urlopen(u, timeout=60).read().decode("utf-8","ignore")
        sups=[l for l in t.splitlines() if l.startswith("!Series_supplementary_file")]
        print(f"\n=== {gse}: {len(sups)} suppl files")
        for s in sups[:12]: print("  ", s[:180])
        if len(sups)>12: print("   ...")
        # sample-level supplementary for first 2 GSMs
        for line in t.splitlines():
            if line.startswith("!Series_sample_id"):
                gsm=line.split("=")[-1].strip(); break
        u2="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=%s&targ=self&form=text&view=full" % gsm
        t2=urllib.request.urlopen(u2, timeout=60).read().decode("utf-8","ignore")
        for l in t2.splitlines():
            if l.startswith("!Sample_supplementary_file"): print("   sample", gsm, l[:160])
    except Exception as e:
        print(gse, "FAIL", repr(e))
