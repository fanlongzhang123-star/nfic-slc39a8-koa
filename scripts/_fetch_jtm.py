
import sys, re, urllib.request
sys.stdout.reconfigure(encoding="utf-8")
url = "https://link.springer.com/journal/12967/submission-guidelines/research-article"
req = urllib.request.Request(url, headers={"User-Agent":"Mozilla/5.0"})
html = urllib.request.urlopen(req, timeout=40).read().decode("utf-8","ignore")
txt = re.sub(r"<[^>]+>", " ", html)
txt = re.sub(r"\s+", " ", txt)
i = txt.lower().find("graphical abstract")
print("LEN", len(txt), "IDX", i)
print(txt[max(0,i-1500):i+1500] if i>=0 else txt[:1500])
