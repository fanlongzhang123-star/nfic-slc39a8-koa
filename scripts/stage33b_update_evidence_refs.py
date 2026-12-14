from docx import Document
import copy, os
root=r"D:\dsh-fdsfhsdkf------dijfidh\ra_koa_study"
pkg=os.path.join(root,"submission_package")
LOG=[]
def run_repl(p,old,new):
    hit=False
    for r in p.runs:
        if old in r.text:
            r.text=r.text.replace(old,new); hit=True
    return hit
def apply_global(doc,repls,label):
    misses=[]
    for old,new in repls:
        found=False
        for p in doc.paragraphs:
            if run_repl(p,old,new): found=True
        for tb in doc.tables:
            for row in tb.rows:
                for c in row.cells:
                    for p in c.paragraphs:
                        if run_repl(p,old,new): found=True
        if not found: misses.append(old[:100])
    LOG.append((label,"misses",misses))

for tag,fn in [("EN","Manuscript_EN_JTM_v18.docx"),("ZH","Manuscript_ZH_v16.docx")]:
    path=os.path.join(pkg,"01_Manuscript",fn); d=Document(path)
    apply_global(d,[("S1–S25","S1–S27"),("S1_to_S25","S1_to_S27"),("QTD000216)","QTD000216, QTD000031)"),("QTD000216）","QTD000216、QTD000031）")],tag)
    d.save(path)
    LOG.append((tag,"save",path))

# SI
path=os.path.join(pkg,"03_Supplementary","Supplementary_Information.docx"); d=Document(path)
apply_global(d,[("Comprehensive Guide to 27 Supplementary Tables","Comprehensive Guide to 29 Supplementary Tables"),("S1–S25","S1–S27"),("S1_to_S25","S1_to_S27"),("All 27 structured Supplementary Tables","All 29 structured Supplementary Tables")],"SI")
# add guide rows
tb=d.tables[0]
for name,rows,cols,desc in [
 ("Table_S26_Continuous_Score","34","16","Four-cohort continuous shared-immune-score correlations for NFIC and SLC39A8 (all samples and disease subsets) plus Fisher-z random-effects meta-analysis; discovery = raw mean of 11 Shared_Core ssGSEA NES, external = within-cohort z mean (stage21)."),
 ("Table_S27_Donor_Level_scRNA","49","10","Donor-level single-cell sensitivity analysis (2 RA donors, 3 KOA donors) across six synovial lineages: donor means, difference, donor-level AUC and exact permutation P; minimum attainable two-sided P is 0.1 at 2 vs 3 donors."),
]:
    newrow=copy.deepcopy(tb.rows[-1]._tr)
    tb._tbl.append(newrow)
    row=tb.rows[-1]
    vals=[name, f"{rows} × {cols}", desc]
    for c,val in zip(row.cells,vals):
        # clear paragraphs except first
        for pp in c.paragraphs[1:]:
            pp._element.getparent().remove(pp._element)
        p=c.paragraphs[0]
        for rr in p.runs[1:]: rr._element.getparent().remove(rr._element)
        if p.runs: p.runs[0].text=val
        else: p.add_run(val)
d.save(path)
# text files
for fn,repls in [("README.txt",[("25 numbered tables S1-S25","27 numbered tables S1-S27")]),("04_Documents/Submission_Checklist.txt",[("S1-S25","S1-S27")])]:
    fp=os.path.join(pkg,fn); s=open(fp,encoding="utf-8",errors="ignore").read()
    for a,b in repls: s=s.replace(a,b)
    open(fp,"w",encoding="utf-8").write(s)
for x in LOG: print(x)
