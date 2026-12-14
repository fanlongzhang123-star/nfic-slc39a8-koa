p = "stage11_revise_EN.py"
s = open(p, encoding="utf-8").read()
s = s.replace('find("Frozen diagnostic transfer (Figure 5C-D)")', 'find("Frozen diagnostic transfer")')
s = s.replace('"The SLC39A8 224-296 segment formed",', '"The SLC39A8 224",')
s = s.replace('"At the protein level, NFIC followed the predicted spatial gradient in human synovium (lower in the lining layer, P = 0.0049) whereas SLC39A8 remained below proteomic detection. The SLC39A8 224-296 segment formed"))',
              '"At the protein level, NFIC followed the predicted spatial gradient in human synovium (lower in the lining layer, P = 0.0049) whereas SLC39A8 remained below proteomic detection. The SLC39A8 224"))')
open(p, "w", encoding="utf-8").write(s)
print("patched")
