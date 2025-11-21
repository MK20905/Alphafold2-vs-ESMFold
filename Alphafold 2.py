import os
import gzip
import pandas as pd

def mean_plddt_from_pdb_gz(file_path):
    """Extract mean pLDDT from an AlphaFold2 .pdb.gz file."""
    plddt_values = []
    with gzip.open(file_path, "rt") as f:  # "rt" = read text mode
        for line in f:
            if line.startswith("ATOM") and  line.split()[2] == 'CA':
                try:
                    # pLDDT (confidence) stored in columns 61–66 (0-indexed slice)
                    plddt = float(line[60:66])
                    plddt_values.append(plddt)
                except:
                    continue
    if len(plddt_values) == 0:
        return None
    return sum(plddt_values) / len(plddt_values)
# import gzip
# import pandas as pd
# import os

# def mean_plddt_from_pdb_gz(file_path):
#     """Compute mean pLDDT using only CA atoms (residue-level confidence)."""
#     plddt_values = []
#     with gzip.open(file_path, "rt") as f:
#         for line in f:
#             # safer residue name check (fixed width column positions)
#             if line.startswith("ATOM") and line[12:16].strip() == "CA":
#                 try:
#                     plddt = float(line[60:66])  # pLDDT (B-factor column)
#                     plddt_values.append(plddt)
#                 except ValueError:
#                     continue
#     if not plddt_values:
#         return None
#     return sum(plddt_values) / len(plddt_values)



folder = "/Users/mk/Downloads/UP000000625_83333_ECOLI_v6"  

results = []
for filename in os.listdir(folder):
    if filename.endswith(".pdb.gz"):
        protein_id = filename.split("-")[1] if "-" in filename else filename.replace(".pdb.gz", "")
        file_path = os.path.join(folder, filename)
        mean_score = mean_plddt_from_pdb_gz(file_path)
        results.append({"protein-ID": protein_id, "pLDDT": mean_score})

# === Save all results to CSV ===
df = pd.DataFrame(results)
df.to_csv("/Users/mk/Downloads/Alphafold/alphafold2_pLDDT_summary12.csv", index=False)
print(f"✅ Total AlphaFold2 files processed: {len(df)}")
print("✅ Saved AlphaFold2 mean pLDDT summary to alphafold2_pLDDT_summary.csv")
print(df.head())
# def mean_plddt_from_pdb_gz(file_path='/Users/mk/Downloads/UP000000625_83333_ECOLI_v4/AF-A0A385XJ53-F1-model_v4.pdb'):
#     import gzip
#     plddt_values = []
#     with gzip.open(file_path, "rt") as f:
#         for line in f:
#             if line.startswith("ATOM"):
#                 plddt = float(line[60:66])
#                 plddt_values.append(plddt)
#     if not plddt_values:
#         return None

#     mean_score = sum(plddt_values) / len(plddt_values)
#     print(f"{os.path.basename(file_path)} → min={min(plddt_values):.2f}, max={max(plddt_values):.2f}, mean={mean_score:.2f}")
#     return mean_score

