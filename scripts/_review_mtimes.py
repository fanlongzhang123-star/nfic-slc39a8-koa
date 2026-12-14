
import os, sys, time, glob
paths = []
paths += glob.glob(r"ra_koa_study/submission_package/**/*", recursive=True)
paths += glob.glob(r"ra_koa_study/_versions/*.docx")
for p in sorted(paths, key=lambda x: -os.path.getmtime(x))[:40]:
    if os.path.isfile(p):
        print(time.strftime("%Y-%m-%d %H:%M:%S", time.localtime(os.path.getmtime(p))), os.path.getsize(p), p)
