
from PIL import Image
import os
files = ["Figure1_MultiCohort_Immune_Subtypes","Figure2_ML_HubGenes_And_MasterTFs","Figure3_SingleCell_Atlas_And_Trajectories",
         "Figure4_Genetic_Causality_MR_SMR_Coloc","Figure5_Trajectory_ECM_ExternalVal","Figure6_SLC39A8_Structural_VirtualScreening",
         "Figure7_Perturbation_TwoArms"]
thumbs = []
W = 900
for f in files:
    im = Image.open("manuscript_figures/%s.png" % f).convert("RGB")
    h = int(im.height * W / im.width)
    thumbs.append(im.resize((W, h), Image.LANCZOS))
cols, gap = 2, 30
rows = (len(thumbs) + 1) // 2
colh = [0, 0]
for i, t in enumerate(thumbs):
    colh[i % 2] += t.height + gap
H = max(colh)
sheet = Image.new("RGB", (cols * W + gap, H), "white")
y = [0, 0]
for i, t in enumerate(thumbs):
    c = i % 2
    sheet.paste(t, (c * (W + gap), y[c]))
    y[c] += t.height + gap
sheet.save("C:/Users/12137/AppData/Local/Temp/contact.png")
print(sheet.size)
