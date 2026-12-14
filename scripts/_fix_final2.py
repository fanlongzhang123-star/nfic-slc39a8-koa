
import openpyxl, os, time
p = "ra_koa_study/submission_package/03_Supplementary/Supplementary_Tables_S1_to_S25.xlsx"
wb = openpyxl.load_workbook(p, read_only=True)
expect = {"Table_S1_Sample_Metadata":360,"Table_S5_Candidate_Set_1":290,"Table_S21_Vina_Library_42":43,
          "Table_S22_SLC39A8_3D_Contacts":16,"Table_S23_Perturbation_Core":31,"Table_S24_FullLength_Redock":43,
          "Table_S25_Membrane_MD":7}
for k,v in expect.items():
    print(k, wb[k].max_row, "expect", v, "OK" if wb[k].max_row == v else "MISMATCH")
wb.close()
for f in ["ra_koa_study/submission_package/03_Supplementary/Supplementary_Information.docx",
          "ra_koa_study/submission_package/03_Supplementary/Supplementary_Tables_S1_to_S25.xlsx"]:
    print(os.path.basename(f), os.path.getsize(f), time.strftime("%H:%M:%S", time.localtime(os.path.getmtime(f))))
