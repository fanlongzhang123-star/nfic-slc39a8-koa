import os
import json
import requests
import pandas as pd

GWAS_DIR = r"d:\Antigravity-------01\ra_koa_study\data\gwas"
OUT_DIR = r"d:\Antigravity-------01\ra_koa_study\results\stage5"
os.makedirs(OUT_DIR, exist_ok=True)

gene_meta = json.load(open(os.path.join(GWAS_DIR, "candidate_genes_grch38.json")))
s3_ml = pd.read_csv(r"d:\Antigravity-------01\ra_koa_study\results\stage3\stage3_ml_feature_selection.csv", index_col=0)
s3_tf = pd.read_csv(r"d:\Antigravity-------01\ra_koa_study\results\stage3\stage3_master_tf_regulons.csv")
core_hub = s3_ml[(s3_ml["RRA_PValue"] < 0.05) | (s3_ml["Selected_Count"] >= 3)].index.tolist()
top_tfs = s3_tf[s3_tf["Concordant_Master_TF"]].head(10)["TF"].tolist()
all_cands = list(dict.fromkeys(core_hub + top_tfs + ["S100A8", "TLR4", "CD14", "SPP1", "CD44", "ITGB1", "MMP1", "IL18"]))

QUERY = """
query TargetInfo($ensemblId: String!) {
  target(ensemblId: $ensemblId) {
    id
    approvedSymbol
    tractability {
      label
      modality
      value
    }
    chemicalProbes {
      id
      drugId
      control
    }
    drugAndClinicalCandidates {
      count
      rows {
        maxClinicalStage
        drug {
          id
          name
          drugType
          maximumClinicalStage
        }
        diseases {
          disease {
            name
          }
        }
      }
    }
  }
}
"""

STAGE_MAP = {"APPROVAL": 4, "PHASE_4": 4, "PHASE_3": 3, "PHASE_2_3": 2.5, "PHASE_2": 2, "PHASE_1_2": 1.5, "PHASE_1": 1, "PRECLINICAL": 0.5, "UNKNOWN": 0}

rows = []
drugs_rows = []
ot_url = "https://api.platform.opentargets.org/api/v4/graphql"

for sym in all_cands:
    if sym not in gene_meta:
        continue
    eid = gene_meta[sym]["id"]
    try:
        r = requests.post(ot_url, json={"query": QUERY, "variables": {"ensemblId": eid}}, timeout=20)
        if r.status_code != 200:
            print(f"  {sym} ({eid}): HTTP {r.status_code} {r.text[:150]}")
            continue
        t = r.json().get("data", {}).get("target")
        if not t:
            continue
        tract = t.get("tractability", [])
        sm_clin = any(x["modality"] == "SM" and x["value"] and ("Clinical" in x["label"] or "Approved" in x["label"]) for x in tract)
        sm_pocket = any(x["modality"] == "SM" and x["value"] and ("Pocket" in x["label"] or "Structure" in x["label"] or "Family" in x["label"]) for x in tract)
        sm_ligand = any(x["modality"] == "SM" and x["value"] and "Ligand" in x["label"] for x in tract)
        ab_clin = any(x["modality"] == "AB" and x["value"] and ("Clinical" in x["label"] or "Approved" in x["label"]) for x in tract)
        ab_loc = any(x["modality"] == "AB" and x["value"] for x in tract)

        probes = t.get("chemicalProbes") or []
        dc = t.get("drugAndClinicalCandidates") or {}
        kd_count = dc.get("count", 0)
        kd_list = dc.get("rows", []) or []

        max_phase = 0.0
        top_drugs = []
        for x in kd_list:
            st = x.get("maxClinicalStage", "UNKNOWN")
            ph = STAGE_MAP.get(st, 0.0)
            if ph > max_phase:
                max_phase = ph
            dr = x.get("drug") or {}
            dname = dr.get("name") or dr.get("id")
            if dname:
                top_drugs.append(f"{dname}({st})")
            dis_names = [d["disease"]["name"] for d in (x.get("diseases") or []) if d.get("disease")][:3]
            drugs_rows.append({
                "Gene": sym, "Drug_ID": dr.get("id"), "Drug_Name": dname,
                "Drug_Type": dr.get("drugType"), "Stage": st, "Phase_Num": ph,
                "Diseases": "; ".join(dis_names),
            })
        top_drugs = list(dict.fromkeys(top_drugs))[:5]

        d_score = (
            0.35 * (max_phase / 4.0) +
            0.25 * float(sm_clin or ab_clin or kd_count > 0) +
            0.20 * float(sm_ligand or len(probes) > 0) +
            0.15 * float(sm_pocket) +
            0.05 * float(ab_loc)
        )
        rows.append({
            "Gene": sym, "Ensembl_ID": eid,
            "SM_Clinical": sm_clin, "SM_Ligand": sm_ligand, "SM_Pocket": sm_pocket,
            "AB_Clinical": ab_clin, "AB_Tractable": ab_loc,
            "N_ChemProbes": len(probes),
            "Known_Drugs_Count": kd_count, "Max_Clinical_Phase": max_phase,
            "Druggability_Score": min(1.0, d_score),
            "Top_Drugs": "; ".join(top_drugs),
        })
        print(f"  {sym}: drugs={kd_count}, maxP={max_phase}, probes={len(probes)}, SM_lig={sm_ligand}, score={d_score:.2f} -> {top_drugs[:3]}")
    except Exception as e:
        print(f"  {sym} ERR: {e}")

pd.DataFrame(rows).to_csv(os.path.join(OUT_DIR, "stage5_opentargets_druggability.csv"), index=False)
pd.DataFrame(drugs_rows).to_csv(os.path.join(OUT_DIR, "stage5_opentargets_drugs_detail.csv"), index=False)
print("\nSaved OpenTargets druggability tables successfully!")
