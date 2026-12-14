
P = "ra_koa_study/scripts/generate_manuscript_figures.py"
lines = open(P, encoding="utf-8").read().split("\n")
for i in range(455, 470):
    print(i+1, "|", lines[i][:120])
