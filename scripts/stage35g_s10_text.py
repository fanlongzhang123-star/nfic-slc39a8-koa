import os
from docx import Document
PKG=r"D:\dsh-fdsfhsdkf------dijfidh\ra_koa_study\submission_package"
def run_repl(p, old, new):
    if old in p.text:
        t=p.text.replace(old,new); runs=p.runs
        if not runs: return False
        runs[0].text=t
        for r in runs[1:]: r._element.getparent().remove(r._element)
        return True
    return False
EN=os.path.join(PKG,"01_Manuscript","Manuscript_EN_JTM_v18.docx")
ZH=os.path.join(PKG,"01_Manuscript","Manuscript_ZH_v16.docx")
SI=os.path.join(PKG,"03_Supplementary","Supplementary_Information.docx")
en_old="whereas SLC39A8 peaked in homeostatic/early-stressed COL2A1/ACAN-high clusters (clusters 0–6 and 10, mean 0.41–0.55) before declining in terminal MMP13/COL1A1/COL1A2-high fibrocartilaginous exhausted clusters (clusters 8–9, mean 0.11–0.23; overall catabolic Spearman ρ = −0.053, P = 0.036; Figure S10), consistent with the transient-activation pattern of the single-donor trajectory rather than a donor-specific artefact."
en_new="whereas SLC39A8 was highest in the COL2A1/ACAN-high clusters 0–6 (mean 0.42–0.54) and lower in clusters 7–11 (mean 0.15–0.35), with the lowest values in the COL1A1/COL1A2-high fibrocartilaginous cluster 7 (0.150) and cluster 11 (0.172) (overall catabolic Spearman ρ = −0.053, P = 0.036; Figure S10); NFIC was highest in clusters 3, 6 and 7 (0.698–0.743) and lowest in clusters 8, 9 and 11 (0.101–0.158). This cluster pattern is consistent with the transient-activation pattern of the single-donor trajectory rather than a donor-specific artefact."
zh_old="而 SLC39A8 则在稳态及早期应激的高表达 COL2A1/ACAN 软骨细胞簇（簇 0–6 与簇 10，均值 0.41–0.55）中达峰，随后在终末高表达 MMP13/COL1A1/COL1A2 的纤维软骨样耗竭簇（簇 8–9，均值 0.11–0.23；整体分解代谢 Spearman ρ = −0.053，P = 0.036；图 S10）中回落，与单供体轨迹所见的短暂激活模式完全一致，而非供体特异性伪影。"
zh_new="而 SLC39A8 在 COL2A1/ACAN 高表达的簇 0–6 中最高（均值 0.42–0.54），在簇 7–11 中较低（均值 0.15–0.35），最低见于高表达 COL1A1/COL1A2 的纤维软骨样簇 7（0.150）与簇 11（0.172）（整体分解代谢 Spearman ρ = −0.053，P = 0.036；图 S10）；NFIC 则在簇 3、6、7 中最高（0.698–0.743），在簇 8、9、11 中最低（0.101–0.158）。该簇水平模式与单供体轨迹所见的短暂激活一致，而非供体特异性伪影。"
s10_old_start="Human OA cartilage single-cell data (GSE104782; 10x Genomics) were reprocessed"
s10_new="Human OA cartilage single-cell data (GSE104782; 10x Genomics) were reprocessed with the same pipeline as the main atlas (log-normalisation, 2,000 HVGs, PCA, Harmony by donor, Leiden clustering at resolution 0.5 with random_state 42), retaining 1,597 chondrocytes from 10 donors (≤160 cells per donor, post-QC). (A) Harmony-integrated UMAP coloured by donor. (B) SLC39A8 expression on the same embedding. (C) Mean log-normalised expression of SLC39A8 and NFIC per donor: both are detectable in every donor (range 0.35–0.53 and 0.29–0.54, respectively). (D) SLC39A8 versus a chondrocyte catabolic score (mean z-score of MMP3/MMP13/ADAMTS5); the correlation is weak and negative (Spearman ρ = −0.05). (E) NFIC versus the same catabolic score; NFIC correlates significantly and inversely across all 1,597 cells (Spearman ρ = −0.203, P = 3.01 × 10⁻¹⁶), arguing against a donor-specific artefact. (F) Cluster-level mean expression of SLC39A8 and NFIC across the 12 Leiden clusters: SLC39A8 is highest in COL2A1/ACAN-high clusters 0–6 (0.42–0.54) and lower in clusters 7–11 (0.15–0.35, lowest in cluster 7 [0.150] and cluster 11 [0.172]); NFIC is highest in clusters 3, 6 and 7 (0.698–0.743) and lowest in clusters 8, 9 and 11 (0.101–0.158)."
for path,old,new,label in [(EN,en_old,en_new,"EN"),(ZH,zh_old,zh_new,"ZH")]:
    d=Document(path); hit=False
    for p in d.paragraphs:
        if run_repl(p,old,new): hit=True
    d.save(path); print(label,hit)
d=Document(SI); hit=False
for p in d.paragraphs:
    if p.text.startswith(s10_old_start):
        run_repl(p,p.text,s10_new); hit=True
d.save(SI); print("SI S10 legend",hit)
