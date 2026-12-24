# Extract 450K beta values for target-gene probes (streaming gzip, low memory)
import gzip, csv, os

v4 = r"E:/宫颈癌巨胞饮(Macropinocytosis)探究/多组学整合_巨胞饮/upgrade_261/optimization_v4"
probe_file = os.path.join(v4, "01_tcga_multiomics", "tables", "methylation_probes_target.csv")
in_file = os.path.join(v4, "inputs", "HumanMethylation450.gz")
out_file = os.path.join(v4, "01_tcga_multiomics", "tables", "methylation_target_probes_matrix.csv.gz")

with open(probe_file, encoding="utf-8") as f:
    probes = {r["probe"] for r in csv.DictReader(f)}
print("target probes:", len(probes))

kept = 0
with gzip.open(in_file, "rt") as fin, gzip.open(out_file, "wt", newline="") as fout:
    header = fin.readline().rstrip("\n").split("\t")
    out = csv.writer(fout, delimiter="\t", lineterminator="\n")
    out.writerow(header)
    for line in fin:
        pid = line.split("\t", 1)[0]
        if pid in probes:
            out.writerow(line.rstrip("\n").split("\t"))
            kept += 1
print("kept rows:", kept)