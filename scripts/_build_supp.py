
import sys, os
sys.stdout.reconfigure(encoding="utf-8")
sys.path.insert(0, os.path.abspath("scripts"))
import export_docx_submission_bundle as ex
print("SUPP_MD", ex.SUPP_MD, os.path.exists(ex.SUPP_MD))
ex.md_to_docx(ex.SUPP_MD, ex.SUPP_DOCX)
print("done", os.path.getsize(ex.SUPP_DOCX))
