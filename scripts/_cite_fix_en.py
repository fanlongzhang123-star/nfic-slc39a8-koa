
# -*- coding: utf-8 -*-
import re
from docx import Document

PATH = "ra_koa_study/submission_package/01_Manuscript/Manuscript_EN_JTM_v17.docx"
d = Document(PATH); ps = d.paragraphs

# mapping produced by the (order-buggy) conversion run: old ref -> provisional number
RENUM = {2:1,1:2,4:3,3:4,7:5,6:6,5:7,10:8,9:9,8:10,13:11,12:12,11:13,16:14,15:15,14:16,19:17,54:18,18:19,17:20,21:21,20:22,24:23,23:24,22:25,25:26,31:27,30:28,29:29,28:30,27:31,26:32,34:33,33:34,32:35,38:36,37:37,36:38,35:39,40:40,39:41,42:42,41:43,43:44,45:45,44:46,46:47,50:48,48:49,47:50,49:51,52:52,51:53,53:54}
INV = {v: k for k, v in RENUM.items()}

BODY_END = next(i for i, p in enumerate(ps) if p.text.strip() == "References")

def expand(tok):
    out = []
    for part in tok.split(","):
        part = part.strip()
        if not part:
            continue
        if "-" in part:
            bits = [b for b in part.split("-") if b.isdigit()]
            if len(bits) >= 2:
                out.extend(range(int(bits[0]), int(bits[-1]) + 1))
            elif len(bits) == 1:
                out.append(int(bits[0]))
        elif part.isdigit():
            out.append(int(part))
    return out

order = []
tokens = re.compile(r"\[(\d[\d,\-]*)\]")
bad_tokens = []
for i in range(BODY_END):
    for m in tokens.finditer(ps[i].text):
        nums = expand(m.group(1))
        if any(x not in INV for x in nums):
            bad_tokens.append((i, m.group(0))); continue
        for prov in nums:
            old = INV[prov]
            if old not in order:
                order.append(old)
print("non-citation tokens skipped:", bad_tokens[:10])
print("cited refs:", len(order))
assert len(order) == 54, len(order)
newmap = {old: i + 1 for i, old in enumerate(order)}

def to_bracket(nums):
    nums = sorted(set(nums)); out, i = [], 0
    while i < len(nums):
        j = i
        while j + 1 < len(nums) and nums[j + 1] == nums[j] + 1: j += 1
        if j - i >= 2: out.append(f"{nums[i]}-{nums[j]}")
        else: out.extend(str(x) for x in nums[i:j + 1])
        i = j + 1
    return "[" + ",".join(out) + "]"

for i in range(BODY_END):
    p = ps[i]
    if not p.runs or "[" not in p.text: continue
    def _sub(m):
        nums = expand(m.group(1))
        if not nums or any(x not in INV for x in nums):
            return m.group(0)
        return to_bracket([newmap[INV[x]] for x in nums])
    txt = tokens.sub(_sub, p.text)
    if txt != p.text:
        p.runs[0].text = txt
        for r in p.runs[1:]: r._element.getparent().remove(r._element)

# ---- references ----
ref_idx = [i for i in range(BODY_END, len(ps)) if re.match(r"^\d+\.\s", ps[i].text.strip())]
old_refs = {}
for i in ref_idx:
    t = ps[i].text.strip()
    n = int(re.match(r"^(\d+)\.", t).group(1))
    old_refs[n] = re.sub(r"^\d+\.\s*", "", t)

old_refs[54] = ("Han H, Cho JW, Lee S, Kim D, Park J, et al. TRRUST v2: an expanded reference database of human and "
                "mouse transcriptional regulatory interactions. Nucleic Acids Research. 2018;46(D1):D380\u2013D386. "
                "doi:10.1093/nar/gkx1078 (PMID: 29087512).")

def normalize_ref(t):
    t = t.strip()
    doi = None; pmid = None
    m = re.search(r"10\.\d{4,9}/[^\s;)\]]+", t)
    if m: doi = m.group(0).rstrip(".,;")
    m2 = re.search(r"PMID:?\s*(\d+)", t)
    if m2: pmid = m2.group(1)
    # special additions
    if t.startswith("Kim JH") and m2 and not doi:
        doi = "10.1016/j.cell.2014.01.007"
    if t.startswith("Eastman P") and not pmid:
        pmid = "28746339"
    body = t
    while True:
        m3 = re.search(r"\s*\((?=[^()]*?(?:doi|PMID))[^()]*\)\s*\.?$", body)
        if m3:
            body = body[:m3.start()]; continue
        break
    body = re.sub(r"\s*;?\s*doi:\s*10\.\S+\s*\.?$", "", body)
    body = re.sub(r"\s*;?\s*PMID:\s*\d+\s*\.?$", "", body)
    body = body.strip().rstrip(".").strip()
    out = body + "."
    if doi: out += " doi:" + doi + "."
    if pmid: out += " PMID: " + pmid + "."
    return out

new_refs = [normalize_ref(old_refs[old]) for old in order]

# rewrite reference paragraphs
for k, idx in enumerate(ref_idx):
    p = ps[idx]
    if k < len(new_refs):
        p.runs[0].text = f"{k+1}. {new_refs[k]}"
        for r in p.runs[1:]: r._element.getparent().remove(r._element)

d.save(PATH)
print("rewrote", len(ref_idx), "reference paragraphs; refs:", len(new_refs))
print("sample new refs:")
for k in (0, 3, 17, 42, 53):
    print(" ", k+1, new_refs[k][:150])
