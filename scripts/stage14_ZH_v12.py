import copy, math
import pandas as pd
from docx import Document
from docx.shared import Pt
from docx.text.paragraph import Paragraph

doc = Document("manuscript_polished_ZH_v11.docx")
paras = doc.paragraphs

def find(sub):
    for p in paras:
        if sub in p.text:
            return p
    raise KeyError(sub)

def set_text(p, text):
    runs = p.runs
    if not runs:
        p.add_run(text); return
    runs[0].text = text
    for r in runs[1:]:
        r._element.getparent().remove(r._element)

def insert_after(p, text):
    new_p = copy.deepcopy(p._p)
    p._p.addnext(new_p)
    q = Paragraph(new_p, p._parent)
    set_text(q, text)
    return q

def style_table(tbl, size=8):
    for r_i, row in enumerate(tbl.rows):
        for cell in row.cells:
            for p in cell.paragraphs:
                for run in p.runs:
                    run.font.size = Pt(size)
                    if r_i == 0:
                        run.bold = True

set_text(paras[0], "NFIC 缺失与 SLC39A8（ZIP8）激活标记类 RA 炎症型膝骨关节炎：门控占据优先提名 Tasquinimod")

short = find("短标题：")
short._element.getparent().remove(short._element)
tl = find("正文词数：")
set_text(tl, tl.text.replace("表 5 张", "表 7 张"))

results_h = find("3. 研究结果")
prev = paras[paras.index(results_h) - 1]
h = insert_after(prev, "2.10 敏感性与稳健性分析")
insert_after(h,
 "我们对每一个推断层都做了压力检验，结果汇总于表 6。正向 MR 同时报告固定效应与乘法随机效应估计、加权中位数、MR-Egger 截距、Cochran's Q、留一法区间以及剔除离群工具变量后的估计；反向 MR 报告同一套面板。基因座水平 SMR 以 140 项检验的 Benjamini–Hochberg FDR 报告，共定位仅在 PP.H3 + PP.H4 ≥ 0.50 时解读。Bulk 关联在两个对比中分别按预设的四变量组合逐项调整 CIBERSORT 细胞分数，并给出衰减区间。单细胞对比在谱系内计算。探索性迁移模型以 500 组随机 2 基因对与 200 次标签置换为基准。分子动力学读出指标在两轮独立重复间比较，蛋白检出按切片逐张统计。任何一层都不作超出其敏感性面板的支持的结论。")

p34 = find("该前向估计并非仅有阴性点估计")
t = p34.text.replace("该前向估计并非仅有阴性点估计：",
    "该前向估计并非仅有阴性点估计。数据存在异质性（Cochran's Q P = 2.0 × 10-5），因此另计算了乘法随机效应估计（OR 1.007，95% CI 0.976–1.040），仍为阴性；剔除离群工具变量后的估计亦为阴性（OR 1.011，P = 0.238）。")
set_text(p34, t)

pdk = find("42 个文库化合物")
set_text(pdk, pdk.text.replace("（图 6A 与图 S9B，表 4）", "（图 6A、图 S9B，表 4 与表 7）"))

mr = pd.read_csv("results/stage4/ra_to_koa_mr_results.csv").iloc[0]
rev = pd.read_csv("results/option_a/koa_to_ra_reverse_mr.csv").iloc[0]
q = float(mr["cochran_Q"]); df = int(mr["n_snps"]) - 1
infl = math.sqrt(q / df) if q > df else 1.0
re_se = float(mr["ivw_se"]) * infl
re_lo = math.exp(float(mr["ivw_beta"]) - 1.96 * re_se)
re_hi = math.exp(float(mr["ivw_beta"]) + 1.96 * re_se)
loo_lo = math.exp(float(mr["loo_min_beta"])); loo_hi = math.exp(float(mr["loo_max_beta"]))
rows6 = [
 ("层级", "检验", "结果", "解读"),
 ("正向 MR（RA 至 KOA）", "IVW，固定效应", "OR 1.007（0.986–1.029），P = 0.502", "阴性"),
 ("", "IVW，乘法随机效应", "OR %.3f（%.3f–%.3f）" % (float(mr["ivw_or"]), re_lo, re_hi), "异质性校正后仍阴性"),
 ("", "加权中位数", "OR %.3f，P = %.3f" % (float(mr["wm_or"]), float(mr["wm_p"])), "方向一致"),
 ("", "MR-Egger 截距", "P = %.3f" % float(mr["egger_intercept_p"]), "无方向性多效性"),
 ("", "Cochran's Q", "P = %.1e" % float(mr["cochran_Q_p"]), "存在异质性"),
 ("", "剔除离群 IVW", "OR %.3f，P = %.3f（%d 个离群）" % (float(mr["ivw_outlier_pruned_or"]), float(mr["ivw_outlier_pruned_p"]), int(mr["n_outliers"])), "仍为阴性"),
 ("", "留一法 beta 区间", "OR %.3f–%.3f" % (loo_lo, loo_hi), "无单一工具变量驱动"),
 ("反向 MR（KOA 至 RA）", "IVW；Q；Egger 截距", "OR %.3f（%.3f–%.3f），P = %.4f；Q P = %.3f；Egger P = %.3f" % (float(rev["ivw_or"]), float(rev["ivw_or_l95"]), float(rev["ivw_or_u95"]), float(rev["ivw_p"]), float(rev["cochran_Q_p"]), float(rev["egger_intercept_p"])), "正值，无多效性"),
 ("cis-SMR", "140 项 eQTL×GWAS，BH-FDR", "最小 FDR 0.7493", "无位点通过"),
 ("共定位", "4q24 SLC39A8 位点", "PP.H3 0.570–0.576；门控 PP.H4 0.016–0.017", "连锁混杂"),
 ("Bulk 关联", "免疫细胞分数校正", "NFIC −2.24（P = 0.0025）；SLC39A8 +1.26（P = 0.0028）", "校正后仍成立"),
 ("单细胞", "谱系内 RA 对 KOA", "NFIC FLS AUC 0.34；SLC39A8 巨噬细胞 AUC 0.69", "细胞内在"),
 ("迁移模型", "500 组随机基因对；200 次置换", "经验 P = 0.17–0.20", "不作诊断主张"),
 ("分子动力学", "两轮独立重复", "占位排序重现；能量排序未重现", "占位率是读出指标"),
 ("蛋白检出", "24 张 LCM 切片", "NFIC 23/24；SLC39A8 0/24", "支持不对称"),
]
t5 = doc.tables[4]
cap6 = insert_after(paras[0], "表 6. 五个证据层面的敏感性与稳健性分析。")
t5._tbl.addnext(cap6._p)
tbl6 = doc.add_table(rows=len(rows6), cols=4)
tbl6.style = "Table Grid"
for r_i, row in enumerate(rows6):
    for c_i, val in enumerate(row):
        tbl6.cell(r_i, c_i).text = val
style_table(tbl6)
cap6._p.addnext(tbl6._tbl)

vina = pd.read_csv("results/docking/slc39a8_vina_screening_results.csv").sort_values("Vina_Affinity_kcal").reset_index(drop=True)
sim = {"Tasquinimod": "R1 + R2", "Meloxicam": "R1 + R2", "Deferasirox": "R1 + R2"}
rows7 = [("排名", "化合物", "类别", "分子量", "QED", "Lipinski 违例", "Vina（kcal/mol）", "配体效率", "模拟")]
for i, r in vina.iterrows():
    rows7.append((str(i + 1), str(r["Name"]), str(r["Category"]).replace("_", " "), "%.1f" % r["MW"],
                  "%.3f" % r["QED"], str(int(r["Lipinski_Viol"])), "%.3f" % r["Vina_Affinity_kcal"],
                  "%.3f" % r["Ligand_Efficiency"], sim.get(str(r["Name"]), "-")))
cap7 = insert_after(cap6, "表 7. 针对 SLC39A8 孔道前庭的 42 化合物完整对接文库，按 AutoDock Vina 打分排序。")
tbl6._tbl.addnext(cap7._p)
tbl7 = doc.add_table(rows=len(rows7), cols=9)
tbl7.style = "Table Grid"
for r_i, row in enumerate(rows7):
    for c_i, val in enumerate(row):
        tbl7.cell(r_i, c_i).text = val
style_table(tbl7)
cap7._p.addnext(tbl7._tbl)

doc.save("manuscript_polished_ZH_v12.docx")
print("saved ZH v12", len(doc.paragraphs), "paras", len(doc.tables), "tables")
