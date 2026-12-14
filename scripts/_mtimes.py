
import sys, os, time
sys.stdout.reconfigure(encoding="utf-8")
files = ["supplementary_materials/FigureS6_MembraneMD_Story.png","supplementary_materials/FigureS7_MembraneMD_Traces.png",
"supplementary_materials/FigureS8_MD_statistics.png","results/md/analysis/mm_energy_summary.csv",
"results/md/analysis/mm_energy_statistics.csv","results/md/analysis/mm_energy_blocks.csv",
"submission_JTM/graphical_abstract.png"]
for f in files:
    print(time.strftime("%Y-%m-%d %H:%M", time.localtime(os.path.getmtime(f))), os.path.getsize(f), f)
