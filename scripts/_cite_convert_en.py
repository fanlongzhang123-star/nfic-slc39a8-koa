
# -*- coding: utf-8 -*-
import re
from docx import Document

PATH = "ra_koa_study/submission_package/01_Manuscript/Manuscript_EN_JTM_v17.docx"
d = Document(PATH)
ps = d.paragraphs

# old ref -> (surname, year, pmid)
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
# Broeren same surname/year: disambiguate by PMID in text
OLD = {n: (s, y, p) for n, s, y, p in REFS}

BODY_END = None
for i, p in enumerate(ps):
    if p.text.strip() == "References":
        BODY_END = i
        break
print("References heading at", BODY_END)

PH = "\x01{}\x02"

def esc(s):
    return re.escape(s)

def depth_at(txt, pos):
    return txt[:pos].count("(") + txt[:pos].count("\uff08") - txt[:pos].count(")") - txt[:pos].count("\uff09")

# special multi-ref
SPECIAL = {
    "Bonaventura et al., 2016 [PMID: 26845700], 2017 [PMID: 28742830]":
        PH.format(48) + "," + PH.format(47),
}

subs = []  # (start, end, replacement) per paragraph handled later

def build_patterns():
    pats = []
    for num, surname, year, pmid in REFS:
        if surname == "Broeren":
            p = re.compile(esc("Broeren") + r" et al\.,\s*2016\s*\[PMID:\s*" + pmid + r"\]")
            pats.append((p, num, "paren"))
        else:
            name = esc(surname) + r"(?:\s+(?:et al\.|and\s+[A-Z][\w\-]+|&\s+[A-Z][\w\-]+))?"
            pats.append((re.compile(name + r",\s*" + str(year) + r"(?:\s*\[PMID:\s*\d+\])?"), num, "paren"))
            pats.append((re.compile(name + r"\s*\((?:" + str(year) + r");?\s*(?:PMID:\s*\d+)?\)"), num, "narr"))
    return pats

PATS = build_patterns()
new_order = []
seen = set()
changes = 0

for idx in range(BODY_END):
    p = ps[idx]
    txt = p.text
    if not txt.strip():
        continue
    for old, new in SPECIAL.items():
        if old in txt:
            txt = txt.replace(old, new)
            changes += 1
    matches = []
    for pat, num, kind in PATS:
        for m in pat.finditer(txt):
            matches.append((m.start(), m.end(), num, kind))
    # drop overlaps: keep longer/earlier priority
    matches.sort(key=lambda x: (x[0], -(x[1] - x[0])))
    picked = []
    occupied_end = -1
    for st, en, num, kind in matches:
        if st < occupied_end:
            continue
        picked.append((st, en, num, kind))
        occupied_end = en
    if not picked:
        if txt != p.text:
            p.runs[0].text = txt
            for r in p.runs[1:]:
                r._element.getparent().remove(r._element)
        continue
    # apply right-to-left using ORIGINAL txt snapshot for depth
    snapshot = txt
    for st, en, num, kind in sorted(picked, key=lambda x: -x[0]):
        names = snapshot[st:en]
        if kind == "narr" and depth_at(snapshot, st) == 0:
            repl = names + " " + PH.format(num)
        else:
            repl = PH.format(num)
        txt = txt[:st] + repl + txt[en:]
        if num not in seen:
            seen.add(num); new_order.append(num)
        changes += 1
    p.runs[0].text = txt
    for r in p.runs[1:]:
        r._element.getparent().remove(r._element)

print("citation replacements:", changes)
print("distinct refs cited:", len(new_order))
missing = [n for n, *_ in REFS if n not in seen]
print("refs never cited:", missing)
print("first-appearance order:", new_order[:15], "...")

# new numbering
renum = {old: i + 1 for i, old in enumerate(new_order)}

# replace placeholders with numbers, merge adjacent brackets
RNG = re.compile(r"\[(\d[\d,\-]*)\]")
def to_bracket(nums):
    nums = sorted(set(nums))
    out, i = [], 0
    while i < len(nums):
        j = i
        while j + 1 < len(nums) and nums[j + 1] == nums[j] + 1:
            j += 1
        if j - i >= 2:
            out.append(f"{nums[i]}-{nums[j]}")
        else:
            out.extend(str(x) for x in nums[i:j + 1])
        i = j + 1
    return "[" + ",".join(out) + "]"

MERGE = re.compile(r"\[(\d[\d,\-]*)\](?:\s*[;,]\s*|\s+and\s+|\s+)\[(\d[\d,\-]*)\]")
for idx in range(BODY_END):
    p = ps[idx]
    txt = p.text
    if "\x01" not in txt:
        continue
    def sub_ph(m):
        return to_bracket([renum[int(m.group(1))]])
    txt = re.sub(r"\x01(\d+)\x02", sub_ph, txt)
    prev = None
    while prev != txt:
        prev = txt
        def merge(m):
            a = [int(x) for x in re.split(r"[,\-]", m.group(1)) if x]
            b = [int(x) for x in re.split(r"[,\-]", m.group(2)) if x]
            return to_bracket(a + b)
        txt = MERGE.sub(merge, txt)
    # (text; [3]) -> (text) [3]
    txt = re.sub(r"\(([^();]{1,120});\s*(\[\d[\d,\-]*\])\)", r"(\1) \2", txt)
    txt = re.sub(r"\((\[\d[\d,\-]*\])\)", r"\1", txt)
    p.runs[0].text = txt
    for r in p.runs[1:]:
        r._element.getparent().remove(r._element)

d.save(PATH)
print("renumber sample:", dict(list(renum.items())[:10]))
