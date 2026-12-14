p = "stage11c_revise_ZH.py"
s = open(p, encoding="utf-8").read()
old = 'i2 = find("6. 横断面设计与拟时序轨迹解释") if any("6. 横断面设计" in p.text for p in paras) else find("6. 横断面设计")'
new = 'i2 = find("6. 横断面研究设计与")'
assert old in s
s = s.replace(old, new)
open(p, "w", encoding="utf-8").write(s)
print("fixed")
