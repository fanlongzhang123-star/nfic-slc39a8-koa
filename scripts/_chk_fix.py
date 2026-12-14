
p = "ra_koa_study/submission_package/04_Documents/Submission_Checklist.txt"
t = open(p, encoding="utf-8").read()
t = t.replace("  [x] EN and ZH versions structurally identical (232 paragraphs each, 7 tables)",
              "  [x] EN and ZH versions structurally identical (231 paragraphs each, 7 tables, 54 references)")
t = t.replace("  [ ] Insert public GitHub/Zenodo URL and DOI in Availability of data and materials & Data and Code Availability",
              "  [ ] Insert public GitHub/Zenodo URL and DOI in Availability of data and materials (single merged section)")
open(p, "w", encoding="utf-8").write(t)
print("checklist updated")
