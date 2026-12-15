"""Munge GWAS Catalog harmonised sumstats into LDSC format, restricted to HapMap3 LD-score SNPs."""
import gzip, os, sys, math, glob
import pandas as pd

ROOT=r"D:\dsh-fdsfhsdkf------dijfidh\ra_koa_study"
LD=os.path.join(ROOT,"data","ldsc","eur_w_ld_chr")
FULL=os.path.join(ROOT,"data","gwas","full")

def hm3_snps():
    s=set()
    for f in sorted(glob.glob(os.path.join(LD,"*.l2.ldscore.gz"))):
        if "6_old" in os.path.basename(f): continue
        d=pd.read_csv(f,sep="\t",usecols=["SNP"])
        s.update(d["SNP"].astype(str))
    return s

def munge(name, path, out, mode, N_const=None):
    hm=hm3_snps(); print(name,"HM3 SNPs",len(hm),flush=True)
    kept={}; nrow=0; nbad=0; nh=0
    with gzip.open(path,"rt",encoding="utf-8",errors="ignore") as fh:
        hdr=fh.readline().rstrip("\n").split("\t")
        idx={h:i for i,h in enumerate(hdr)}
        if mode=="RA":
            need=["effect_allele","other_allele","beta","standard_error","rsid","p_value"]
        else:
            need=["effect_allele","other_allele","odds_ratio","standard_error","rsid","p_value","NCASES","NCONTROLS","ci_lower","ci_upper"]
        for c in need:
            if c not in idx: raise RuntimeError(f"{name} missing column {c}; have {hdr}")
        for line in fh:
            nrow+=1
            p=line.rstrip("\n").split("\t")
            try:
                snp=p[idx["rsid"]]
                if not snp or snp=="NA" or snp not in hm: continue
                nh+=1
                a1=p[idx["effect_allele"]].upper(); a2=p[idx["other_allele"]].upper()
                if len(a1)!=1 or len(a2)!=1 or a1==a2: continue
                if mode=="RA":
                    beta=float(p[idx["beta"]]); se=float(p[idx["standard_error"]]); N=float(N_const)
                else:
                    orv=float(p[idx["odds_ratio"]])
                    se_raw=p[idx["standard_error"]]
                    if orv<=0: continue
                    beta=math.log(orv)
                    if se_raw in ("NA","",".") or se_raw is None:
                        lo=float(p[idx["ci_lower"]]); hi=float(p[idx["ci_upper"]])
                        if lo<=0 or hi<=0 or hi<=lo: continue
                        se=(math.log(hi)-math.log(lo))/(2*1.959963984540054)
                    else:
                        se=float(se_raw)
                    nc=float(p[idx["NCASES"]]); nct=float(p[idx["NCONTROLS"]])
                    N=4.0/(1.0/nc+1.0/nct)
                if not (se>0) or not math.isfinite(beta) or not math.isfinite(N): continue
                z=beta/se
                if not math.isfinite(z): continue
                pv=p[idx["p_value"]]
                # KOA file contains cohort-level rows: keep the row with the largest
                # effective N for each HM3 rsid (preferring the overall meta row when present).
                if snp in kept:
                    if mode=="RA" or N <= kept[snp][3]:
                        continue
                kept[snp]=(a1,a2,z,N)
            except Exception:
                nbad+=1
                continue
    print(name,"rows",nrow,"HM3 hits",nh,"kept",len(kept),"bad",nbad,flush=True)
    with gzip.open(out,"wt") as w:
        w.write("SNP\tA1\tA2\tZ\tN\n")
        for snp,(a1,a2,z,N) in kept.items():
            w.write(f"{snp}\t{a1}\t{a2}\t{z:.6g}\t{N:.0f}\n")
    print(name,"wrote",out,flush=True)

if __name__=="__main__":
    which=sys.argv[1] if len(sys.argv)>1 else "RA"
    if which=="RA":
        neff=4/(1/22350+1/74823)
        print("RA N_eff",neff)
        munge("RA",os.path.join(FULL,"RA_GCST90132223.h.tsv.gz"),os.path.join(FULL,"RA_GCST90132223.ldsc.sumstats.gz"),"RA",neff)
    else:
        munge("KOA",os.path.join(FULL,"KOA_GCST90566800.h.tsv.gz"),os.path.join(FULL,"KOA_GCST90566800.ldsc.sumstats.gz"),"KOA")
