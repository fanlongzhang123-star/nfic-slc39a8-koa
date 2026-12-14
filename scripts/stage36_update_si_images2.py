import zipfile, os, shutil
root=r"D:\dsh-fdsfhsdkf------dijfidh\ra_koa_study"
docx=os.path.join(root,"submission_package","03_Supplementary","Supplementary_Information.docx")
shutil.copy2(docx, os.path.join(root,"_versions","Supplementary_Information_pre_S4S10_update.docx"))
newimg={
 "word/media/image4.png": os.path.join(root,"supplementary_materials","FigureS4_Perturbation_Validation.png"),
 "word/media/image10.png": os.path.join(root,"supplementary_materials","FigureS10_Multidonor_Cartilage.png"),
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
