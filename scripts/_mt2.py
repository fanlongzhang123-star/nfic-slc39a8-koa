
import sys, os, time
sys.stdout.reconfigure(encoding="utf-8")
for f in ["supplementary_materials/Supplementary_Information_OptionA_RA_KOA.md",
          "supplementary_materials/Supplementary_Information_OptionA_RA_KOA.docx",
          "submission_JTM/03_Supplementary/Supplementary_Information_OptionA_RA_KOA.docx",
          "scripts/export_docx_submission_bundle.py"]:
    print(time.strftime("%Y-%m-%d %H:%M:%S", time.localtime(os.path.getmtime(f))), os.path.getsize(f), f)
