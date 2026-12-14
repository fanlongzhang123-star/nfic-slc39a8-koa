
import zipfile, re, sys
files = [r"ra_koa_study/submission_package/01_Manuscript/Manuscript_EN_JTM_v17.docx",
         r"ra_koa_study/submission_package/01_Manuscript/Manuscript_ZH_v15.docx",
         r"ra_koa_study/submission_package/03_Supplementary/Supplementary_Information.docx",
         r"ra_koa_study/submission_package/04_Documents/Cover_Letter_JTM.docx"]
for f in files:
    print("====", f)
    z = zipfile.ZipFile(f)
    try:
        core = z.read("docProps/core.xml").decode("utf-8", "replace")
        for tag in ["dc:title","dc:creator","cp:lastModifiedBy","dcterms:created","dcterms:modified","cp:revision"]:
            m = re.search("<%s[^>]*>(.*?)</%s>" % (tag, tag), core)
            if m: print("  ", tag, "=", m.group(1))
    except KeyError:
        print("   no core.xml")
    try:
        app = z.read("docProps/app.xml").decode("utf-8", "replace")
        m = re.search("<Application>(.*?)</Application>", app)
        if m: print("   app =", m.group(1))
    except KeyError: pass
    d = z.read("word/document.xml").decode("utf-8", "replace")
    print("   w:ins =", len(re.findall(r"<w:ins ", d)), " w:del =", len(re.findall(r"<w:del ", d)),
          " docChars =", len(d))
