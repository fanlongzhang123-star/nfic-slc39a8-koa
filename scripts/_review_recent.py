
import os, time
root = "ra_koa_study"
hits = []
for dp, dn, fn in os.walk(root):
    if "_versions" in dp or ".git" in dp: continue
    for f in fn:
        p = os.path.join(dp, f)
        try: m = os.path.getmtime(p)
        except OSError: continue
        if m > time.mktime(time.strptime("2026-12-13 13:00:00", "%Y-%m-%d %H:%M:%S")):
            hits.append((m, os.path.getsize(p), p))
for m, s, p in sorted(hits, reverse=True)[:60]:
    print(time.strftime("%Y-%m-%d %H:%M:%S", time.localtime(m)), s, p)
