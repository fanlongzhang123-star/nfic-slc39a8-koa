import requests, time, os, concurrent.futures, sys
base=r"D:\dsh-fdsfhsdkf------dijfidh\ra_koa_study\data\gwas\full"; os.makedirs(base,exist_ok=True)
jobs=[
 ("RA_GCST90132223.h.tsv.gz","http://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90132001-GCST90133000/GCST90132223/harmonised/GCST90132223.h.tsv.gz",365067300),
 ("KOA_GCST90566800.h.tsv.gz","http://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90566001-GCST90567000/GCST90566800/harmonised/GCST90566800.h.tsv.gz",1118906760),
]
chunk=2*1024*1024
for name,url,total in jobs:
    out=os.path.join(base,name); parts=os.path.join(base,name+".parts"); os.makedirs(parts,exist_ok=True)
    if os.path.exists(out) and os.path.getsize(out)==total:
        print(name,"already complete",flush=True); continue
    ranges=[(i,s,min(total-1,s+chunk-1)) for i,s in enumerate(range(0,total,chunk))]
    todo=[r for r in ranges if not (os.path.exists(os.path.join(parts,f"{r[0]:05d}.part")) and os.path.getsize(os.path.join(parts,f"{r[0]:05d}.part"))==r[2]-r[1]+1)]
    print(name,"parts",len(ranges),"todo",len(todo),flush=True)
    def get(item):
        i,s,e=item; fn=os.path.join(parts,f"{i:05d}.part"); want=e-s+1
        for att in range(6):
            try:
                r=requests.get(url,headers={"Range":f"bytes={s}-{e}"},timeout=90)
                if r.status_code in (200,206) and len(r.content)==want:
                    open(fn,"wb").write(r.content); return i,True,want
            except Exception:
                time.sleep(1.5*(att+1))
        return i,False,0
    t=time.time(); ok=0; fail=0; got=0
    with concurrent.futures.ThreadPoolExecutor(max_workers=16) as ex:
        for i,good,n in ex.map(get,todo):
            if good: ok+=1; got+=n
            else: fail+=1
            if (ok+fail)%25==0:
                print(name,"progress",ok+fail,"/",len(todo),"fail",fail,"got",round(got/1e6,1),"MB","sec",round(time.time()-t,1),"MB/s",round(got/1e6/(time.time()-t),2),flush=True)
    print(name,"worker done ok",ok,"fail",fail,"sec",round(time.time()-t,1),flush=True)
    if fail==0:
        with open(out,"wb") as w:
            for i,s,e in ranges: w.write(open(os.path.join(parts,f"{i:05d}.part"),"rb").read())
        print(name,"assembled",os.path.getsize(out),flush=True)
    else:
        print(name,"HAS FAILURES",fail,flush=True)
print("ALL DONE",flush=True)
