
p = "scripts/add_graphical_abstract.py"
s = open(p, encoding="utf-8").read()
old_en = ('"low-inflammation KOA into an RA-like, high-inflammation synovial state; forward Mendelian randomization "\n'
          '"excludes shared RA\\u2013KOA polygenic liability (OR = 1.007, P = 0.50), locating the driver in a local "\n'
          '"synovial-to-cartilage circuit. ')
new_en = ('"low-inflammation KOA into an RA-like, high-inflammation synovial state; forward Mendelian randomization "\n'
          '"found no effect of RA liability on primary KOA (OR = 1.007, P = 0.50), pointing to a local "\n'
          '"synovial-to-cartilage circuit rather than shared polygenic susceptibility. ')
assert old_en in s, "EN anchor missing"
s = s.replace(old_en, new_en)
old_zh = '正向孟德尔随机化排除了 "'
new_zh = '正向孟德尔随机化未检出 RA 遗传易感性对原发性 KOA 的效应'
assert old_zh in s, "ZH anchor missing"
open(p, "w", encoding="utf-8").write(s)
print("patched captions")
