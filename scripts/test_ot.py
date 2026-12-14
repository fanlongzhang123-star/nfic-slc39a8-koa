import requests
q = """
{
  target(ensemblId: "ENSG00000136869") {
    id
    approvedSymbol
    tractability { label modality value }
    chemicalProbes { id control drugId origin }
    drugAndClinicalCandidates {
      count
      rows {
        id
        maxClinicalStage
        drug { id name drugType maximumClinicalTrialPhase }
      }
    }
  }
}
"""
r = requests.post("https://api.platform.opentargets.org/api/v4/graphql", json={"query": q}, timeout=15)
print(r.status_code, r.text[:700])
