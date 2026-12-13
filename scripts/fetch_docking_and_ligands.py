import os
import re
import time
import json
import requests
import pandas as pd

DOCK_DIR = r"d:\Antigravity-------01\ra_koa_study\results\docking"
os.makedirs(DOCK_DIR, exist_ok=True)

# 1. Check AutoDock Vina Windows binary on GitHub releases
print("=== 1. Checking AutoDock Vina Windows Binary ===", flush=True)
for tag in ["v1.2.5", "v1.2.3"]:
    u = f"https://github.com/ccsb-scripps/AutoDock-Vina/releases/expanded_assets/{tag}"
    r = requests.get(u, timeout=15)
    if r.status_code == 200:
        links = re.findall(r'href="([^"]*vina[^"]*)"', r.text, re.I)
        print(f"  {tag} assets:", links[:10], flush=True)
        win_links = [l for l in links if "win" in l.lower()]
        if win_links:
            dl_url = "https://github.com" + win_links[0]
            fname = os.path.basename(win_links[0])
            out_bin = os.path.join(DOCK_DIR, fname)
            if not os.path.exists(out_bin):
                print(f"  Downloading {dl_url} ...", flush=True)
                rb = requests.get(dl_url, timeout=60)
                if rb.status_code == 200:
                    open(out_bin, "wb").write(rb.content)
                    print(f"  Saved {out_bin} ({len(rb.content)} bytes)", flush=True)
            break

# Also check if meeko / vina pip wheel exists (just check PyPI JSON, no install yet)
r_pypi = requests.get("https://pypi.org/pypi/vina/json", timeout=15)
if r_pypi.status_code == 200:
    urls = r_pypi.json().get("urls", [])
    print("  PyPI vina files:", [u["filename"] for u in urls if "win" in u["filename"].lower() or "cp314" in u["filename"].lower()][:5], flush=True)

# 2. Fetch curated RA/OA/Chelator/Natural-Product small-molecule library from PubChem
compounds = [
    # Chelators & DMARDs
    ("D-penicillamine", "RA_DMARD_Chelator"),
    ("Trientine", "Metal_Chelator"),
    ("Clioquinol", "Metal_Ionophore_Chelator"),
    ("Deferasirox", "FDA_Tridentate_Chelator"),
    ("Deferiprone", "FDA_Chelator"),
    ("TPEN", "Classic_Zn_Chelator"),
    ("Pyrithione", "Zn_Ionophore"),
    ("Doxycycline", "FDA_MMP_Zn_Inhibitor"),
    ("Minocycline", "FDA_Tetracycline"),
    ("Sulfasalazine", "RA_DMARD"),
    ("Methotrexate", "RA_DMARD"),
    ("Leflunomide", "RA_DMARD"),
    ("Teriflunomide", "RA_DMARD_Active"),
    ("Hydroxychloroquine", "RA_DMARD"),
    ("Iguratimod", "RA_DMARD"),
    ("Tofacitinib", "RA_JAKi"),
    ("Baricitinib", "RA_JAKi"),
    ("Upadacitinib", "RA_JAKi"),
    # OA / Anti-inflammatory / Chondroprotective
    ("Diacerein", "OA_Clinical_Drug"),
    ("Rhein", "OA_Active_Metabolite"),
    ("Celecoxib", "OA_RA_NSAID"),
    ("Meloxicam", "OA_RA_NSAID"),
    ("Resatorvid", "TLR4_Inhibitor"),
    ("Paquinimod", "S100A9_Inhibitor"),
    ("Tasquinimod", "S100A9_Inhibitor"),
    ("Curcumin", "Natural_Polyphenol"),
    ("Quercetin", "Natural_Flavonoid_Chelator"),
    ("Resveratrol", "Natural_Polyphenol"),
    ("Epigallocatechin gallate", "Natural_Catechin"),
    ("Baicalein", "Natural_Flavone"),
    ("Icariin", "Chondroprotective_Flavonoid"),
    ("Berberine", "Natural_Alkaloid"),
    ("Tanshinone IIA", "Natural_Diterpene"),
    ("Celastrol", "Natural_Triterpene"),
    ("Nobiletin", "Natural_Flavonoid"),
    ("Genistein", "Natural_Isoflavone"),
    # Channel blockers / Reference
    ("Amiloride", "Ion_Transporter_Blocker"),
    ("Verapamil", "Calcium_Channel_Blocker"),
    ("Nifedipine", "Calcium_Channel_Blocker"),
    ("Ebselen", "Organoselenium_Inhibitor"),
    ("Indomethacin", "NSAID"),
    ("Naproxen", "NSAID"),
]

print(f"\n=== 2. Fetching {len(compounds)} Small Molecules from PubChem ===", flush=True)
lig_rows = []
for name, cat in compounds:
    url = f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/{requests.utils.quote(name)}/property/IsomericSMILES,ConnectivitySMILES,MolecularWeight,XLogP,HBondDonorCount,HBondAcceptorCount,TPSA/JSON"
    try:
        r = requests.get(url, timeout=15)
        if r.status_code == 200:
            prop = r.json()["PropertyTable"]["Properties"][0]
            smi = prop.get("IsomericSMILES") or prop.get("SMILES") or prop.get("ConnectivitySMILES")
            lig_rows.append({
                "Name": name,
                "Category": cat,
                "CID": prop.get("CID"),
                "SMILES": smi,
                "MW": prop.get("MolecularWeight"),
                "XLogP": prop.get("XLogP"),
                "HBD": prop.get("HBondDonorCount"),
                "HBA": prop.get("HBondAcceptorCount"),
                "TPSA": prop.get("TPSA"),
            })
            print(f"  OK {name:26s} (CID={prop.get('CID')}, MW={prop.get('MolecularWeight')})", flush=True)
        else:
            print(f"  MISS {name}: HTTP {r.status_code}", flush=True)
    except Exception as e:
        print(f"  ERR {name}: {e}", flush=True)
    time.sleep(0.22)

lig_df = pd.DataFrame(lig_rows)
lig_df.to_csv(os.path.join(DOCK_DIR, "ligand_library.csv"), index=False)
print(f"\nSaved ligand_library.csv with {len(lig_df)} compounds!", flush=True)
