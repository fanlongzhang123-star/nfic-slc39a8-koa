
import sys, urllib.request
sys.stdout.reconfigure(encoding="utf-8")
urls = [
 "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE104nnn/GSE104782/suppl/GSE104782_allcells_UMI_count.txt.gz",
 "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE104nnn/GSE104782/suppl/GSE104782_all_processed_data_barcode.txt.gz",
 "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE104nnn/GSE104782/suppl/GSE104782_Table_Cell_quality_information_and_clustering_information.xlsx",
 "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE169nnn/GSE169454/suppl/GSE169454_OA_gene_expression_matrix.tsv.gz",
 "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE169nnn/GSE169454/suppl/GSE169454_OA_gene_expression_barcodes.tsv.gz",
 "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE169nnn/GSE169454/suppl/GSE169454_OA_gene_expression_features.tsv.gz",
]
for u in urls:
    try:
        req = urllib.request.Request(u, method="HEAD")
        r = urllib.request.urlopen(req, timeout=40)
        n = r.headers.get("Content-Length")
        print(f"{int(n)/1e6:8.1f} MB  {u.split('/')[-1]}")
    except Exception as e:
        print("FAIL", u.split('/')[-1], repr(e))
