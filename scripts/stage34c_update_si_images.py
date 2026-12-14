import zipfile, os, shutil
root=r"D:\dsh-fdsfhsdkf------dijfidh\ra_koa_study"
docx=os.path.join(root,"submission_package","03_Supplementary","Supplementary_Information.docx")
backup=os.path.join(root,"_versions","Supplementary_Information_pre_S13S14_update.docx")
shutil.copy2(docx, backup)
newimg={
 "word/media/image13.png": os.path.join(root,"submission_package","02_Figures","FigureS13_GO_Enrichment_Crosstalk.png"),
 "word/media/image14.png": os.path.join(root,"submission_package","02_Figures","FigureS14_SHAP_LASSO.png"),
}
tmp=docx+".tmp"
with zipfile.ZipFile(docx,"r") as zin, zipfile.ZipFile(tmp,"w",zipfile.ZIP_DEFLATED) as zout:
    for item in zin.infolist():
        data=zin.read(item.filename)
        if item.filename in newimg:
            data=open(newimg[item.filename],"rb").read()
        zout.writestr(item,data)
os.replace(tmp,docx)
print("replaced", list(newimg))
