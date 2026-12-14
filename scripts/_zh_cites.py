
# -*- coding: utf-8 -*-
import re
from docx import Document

EN = "ra_koa_study/submission_package/01_Manuscript/Manuscript_EN_JTM_v17.docx"
ZH = "ra_koa_study/submission_package/01_Manuscript/Manuscript_ZH_v15.docx"

REFS = [
 (1,"Awad",2026,"42824590"),(2,"Braun",2026,"43120629"),(3,"Jia",2023,"36669387"),
 (4,"Kim",2014,"24529376"),(5,"Woetzel",2014,"24690414"),(6,"Johnson",2007,"16632515"),
 (7,"Guo",2017,"28455435"),(8,"Broeren",2016,"26711533"),(9,"Broeren",2016,"27870898"),
 (10,"Fisch",2018,"30081074"),(11,"Newman",2015,""),(12,"Barbie",2009,""),
 (13,"Becht",2016,""),(14,"Smyth",2004,"16646809"),(15,"Ritchie",2015,""),
 (16,"Langfelder",2008,""),(17,"Kursa",2010,""),(18,"Garcia-Alonso",2019,""),
 (19,"Türei",2021,""),(20,"Floudas",2022,"35701153"),(21,"Chou",2020,"32616761"),
 (22,"Korsunsky",2019,"31740819"),(23,"Becht",2019,""),(24,"Traag",2019,""),
 (25,"Wolf",2018,""),(26,"Ishigaki",2022,""),(27,"Hatzikotoulas",2025,"40205036"),
 (28,"McDonald",2022,"36411363"),(29,"Verma",2024,"39024449"),(30,"Sakaue",2021,""),
 (31,"Kerimov",2021,""),(32,"Burgess",2013,""),(33,"Bowden",2016,"27061298"),
 (34,"Bowden",2015,""),(35,"Zhu",2016,""),(36,"Wang",2020,""),(37,"Hemani",2017,""),
 (38,"Giambartolomei",2014,""),(39,"Jumper",2021,""),(40,"O'Boyle",2011,""),
 (41,"Halgren",1996,""),(42,"Eberhardt",2021,""),(43,"Son",2017,"29247173"),
 (44,"Subramanian",2005,""),(45,"Fang",2023,""),(46,"Eastman",2017,""),
 (47,"Bonaventura",2017,"28742830"),(48,"Bonaventura",2016,"26845700"),
 (49,"Du",2025,"40240578"),(50,"Gao",2025,"41007174"),(51,"Pili",2011,"21931019"),
 (52,"Sternberg",2016,"27298414"),(53,"Björk",2009,"19402754"),
 (54,"Han",2018,"29087512"),
]
BY_KEY = {}
for num, sur, yr, pm in REFS:
    BY_KEY.setdefault((sur.lower(), yr), []).append((num, pm))

de = Document(EN); pe = de.paragraphs
start_en = next(i for i, p in enumerate(pe) if p.text.strip() == "References")
en_refs = [p.text.strip() for p in pe[start_en+1:] if re.match(r"^\d+\.\s", p.text.strip())]
old2new = {}
for new, txt in enumerate(en_refs, start=1):
    body = re.sub(r"^\d+\.\s*", "", txt)
    sur = body.split()[0].rstrip(",.")
    m_year = re.search(r"\.\s+((?:19|20)\d{2})\s*[;:(]", body)
    if m_year:
        year = int(m_year.group(1))
    else:
        y = [int(x) for x in re.findall(r"\b((?:19|20)\d{2})\b", body)]
        y = [x for x in y if 1960 <= x <= 2026]
        year = y[-1] if y else None
    pm = re.search(r"PMID:\s*(\d+)", body); pm = pm.group(1) if pm else ""
    cands = BY_KEY.get((sur.lower(), year), [])
    pick = None
    for num, pmid in cands:
        if pm and pmid == pm:
            pick = num; break
    if pick is None and len(cands) == 1:
        pick = cands[0][0]
    old2new[pick] = new
assert len(old2new) == 54

d = Document(ZH); ps = d.paragraphs
BODY_END = next(i for i, p in enumerate(ps) if p.text.strip() in ("References", "参考文献"))
def setp(i, t):
    p = ps[i]
    if p.runs:
        p.runs[0].text = t
        for r in p.runs[1:]: r._element.getparent().remove(r._element)
    else: p.add_run(t)

PH = "[[C{}]]"
SPECIAL = {"Bonaventura et al., 2016 [PMID: 26845700], 2017 [PMID: 28742830]": "[[C48]],[[C47]]"}
pats = [(re.compile(r"Kim\s*等人\s*2014\s*年?"), 4, "cn"), (re.compile(r"Sakaue\s*等人\s*[（(]?\s*2021\s*[）)]?"), 30, "cn")]
for num, surname, year, pmid in REFS:
    if surname == "Broeren":
        pats.append((re.compile(re.escape("Broeren") + r"\s*et al\.,\s*2016\s*\[PMID:\s*" + pmid + r"\]"), num, "paren"))
    else:
        name = re.escape(surname) + r"(?:\s+(?:et al\.|and\s+[A-Z][\w\-]+|&\s+[A-Z][\w\-]+))?"
        pats.append((re.compile(name + r",\s*" + str(year) + r"(?:\s*\[PMID:\s*\d+\])?"), num, "paren"))
        pats.append((re.compile(name + r"\s*\((?:" + str(year) + r");?\s*(?:PMID:\s*\d+)?\)"), num, "narr"))

def depth_at(txt, pos):
    return (txt[:pos].count("(") + txt[:pos].count("\uff08")) - (txt[:pos].count(")") + txt[:pos].count("\uff09"))

changes = 0
for i in range(BODY_END):
    p = ps[i]; txt = p.text
    if not txt.strip() or not p.runs: continue
    for old, new in SPECIAL.items():
        if old in txt:
            txt = txt.replace(old, new); changes += 1
    matches = []
    for pat, num, kind in pats:
        for m in pat.finditer(txt):
            matches.append((m.start(), m.end(), num, kind))
    matches.sort(key=lambda x: (x[0], -(x[1] - x[0])))
    picked, occ = [], -1
    for st, en, num, kind in matches:
        if st < occ: continue
        picked.append((st, en, num, kind)); occ = en
    if not picked: continue
    snapshot = txt
    for st, en, num, kind in sorted(picked, key=lambda x: -x[0]):
        seg = snapshot[st:en]
        if kind == "cn":
            repl = seg.rstrip("\u5e74") + " " + PH.format(num)
        elif kind == "narr" and depth_at(snapshot, st) == 0:
            repl = seg + " " + PH.format(num)
        else:
            repl = PH.format(num)
        txt = txt[:st] + repl + txt[en:]
        changes += 1
    setp(i, txt)
print("ZH citation replacements:", changes)

def to_bracket(nums):
    nums = sorted(set(nums)); out, i = [], 0
    while i < len(nums):
        j = i
        while j + 1 < len(nums) and nums[j + 1] == nums[j] + 1: j += 1
        if j - i >= 2: out.append(f"{nums[i]}-{nums[j]}")
        else: out.extend(str(x) for x in nums[i:j + 1])
        i = j + 1
    return "[" + ",".join(out) + "]"

MERGE = re.compile(r"\[(\d[\d,\-]*)\](?:\s*[;,；，]\s*|\s+and\s+|\s+)\[(\d[\d,\-]*)\]".replace("\\uff1b", "；").replace("\\uff0c", "，"))
anchors = re.compile(r"(?<![A-Za-z])" + "\u0000")
for i in range(BODY_END):
    p = ps[i]; txt = p.text
    if "[[C" not in txt: continue
    txt = re.sub(r"\[\[C(\d+)\]\]", lambda m: to_bracket([old2new[int(m.group(1))]]), txt)
    prev = None
    while prev != txt:
        prev = txt
        def merge(m):
            a = [int(x) for x in re.split(r"[,\-]", m.group(1)) if x]
            b = [int(x) for x in re.split(r"[,\-]", m.group(2)) if x]
            return to_bracket(a + b)
        txt = MERGE.sub(merge, txt)
    txt = re.sub("（([^（）;]{1,120})[;；]\s*(\[\d[\d,\-]*\])）", "（\\1）\\2", txt)
    txt = re.sub("（(\[\d[\d,\-]*\])）", "\\1", txt)
    txt = re.sub(r"\((\[\d[\d,\-]*\])\)", r"\1", txt)
    setp(i, txt)

# reference list: copy EN entries verbatim
ref_idx = [i for i in range(BODY_END, len(ps)) if re.match(r"^\d+\.\s", ps[i].text.strip())]
print("ZH ref paragraphs before sync:", len(ref_idx))
for k, idx in enumerate(ref_idx):
    if k < len(en_refs):
        setp(idx, en_refs[k])
if len(en_refs) > len(ref_idx):
    extra = en_refs[len(ref_idx)]
    newp = d.add_paragraph(extra)
    newp.style = ps[ref_idx[-1]].style

d.save(ZH)
print("saved. refs now:", len(en_refs))
