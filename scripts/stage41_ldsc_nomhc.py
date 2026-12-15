import gzip, glob, os, pandas as pd
ROOT=r"D:\dsh-fdsfhsdkf------dijfidh\ra_koa_study"; LD=os.path.join(ROOT,"data","ldsc","eur_w_ld_chr"); FULL=os.path.join(ROOT,"data","gwas","full")
mhc=set()
for f in glob.glob(os.path.join(LD,"*.l2.ldscore.gz")):
    if "6_old" in os.path.basename(f): continue
    d=pd.read_csv(f,sep="\t",usecols=["CHR","SNP","BP"])
    d6=d[(d["CHR"].astype(str)=="6") & (d["BP"]>=25_000_000) & (d["BP"]<=35_000_000)]
    mhc.update(d6["SNP"].astype(str))
print("MHC SNPs",len(mhc))
for name in ["RA_GCST90132223","KOA_GCST90566800"]:
    inp=os.path.join(FULL,name+".ldsc.sumstats.gz"); out=os.path.join(FULL,name+".noMHC.ldsc.sumstats.gz"); n=0; k=0
    with gzip.open(inp,"rt") as fi, gzip.open(out,"wt") as fo:
        fo.write(fi.readline()); 
        for line in fi:
            n+=1
            if line.split("\t",1)[0] in mhc: continue
            fo.write(line); k+=1
    print(name,"in",n,"out",k)
