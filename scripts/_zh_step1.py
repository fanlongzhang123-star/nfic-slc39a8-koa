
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

# ---- EN reference texts and old->new mapping ----
de = Document(EN); pe = de.paragraphs
start_en = next(i for i, p in enumerate(pe) if p.text.strip() == "References")
en_refs = [p.text.strip() for p in pe[start_en+1:] if False] if False else [p.text.strip() for p in pe[start_en+1:] if re.match(r"^\d+\.\s", p.text.strip())]
print("EN refs:", len(en_refs))
old2new = {}
for new, txt in enumerate(en_refs, start=1):
    body = re.sub(r"^\d+\.\s*", "", txt)
    sur = body.split()[0].rstrip(",.")
    yrs = re.findall(r"\b(19|20)\d{2}\b", body)
    m_year = re.search(r"\.\s+((?:19|20)\d{2})\s*[;:(]", body)
    if m_year:
        year = int(m_year.group(1))
    else:
        yrs_all = [int(x) for x in re.findall(r"\b((?:19|20)\d{2})\b", body)]
        yrs_ok = [y for y in yrs_all if 1960 <= y <= 2026]
        year = yrs_ok[-1] if yrs_ok else None
    pm = re.search(r"PMID:\s*(\d+)", body)
    pm = pm.group(1) if pm else ""
    cands = BY_KEY.get((sur.lower(), year), [])
    pick = None
    for num, pmid in cands:
        if pm and pmid == pm:
            pick = num; break
    if pick is None and len(cands) == 1:
        pick = cands[0][0]
    if pick is None:
        print("UNMATCHED ref", new, sur, year, pm, cands)
        continue
    old2new[pick] = new
print("mapped:", len(old2new), "unique:", len(set(old2new.values())))
missing = [n for n, *_ in REFS if n not in old2new]
print("unmapped old refs:", missing)
