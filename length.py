import gzip
import os
import pandas as pd

def get_protein_length(file_path):
    """Count the number of residues (CA atoms) in a PDB.gz structure."""
    count = 0
    with gzip.open(file_path, "rt") as f:
        for line in f:
            if line.startswith("ATOM") and line[12:16].strip() == "CA":
                count += 1
    return count

# Example: process all AlphaFold2 structures
folder = folder = "/Users/mk/Downloads/UP000000625_83333_ECOLI_v4"  
results = []

for fname in os.listdir(folder):
    if fname.endswith(".pdb.gz"):
        path = os.path.join(folder, fname)
        length = get_protein_length(path)
        results.append({"protein-ID": fname.split("-")[1], "length": length})

df_lengths = pd.DataFrame(results)
df_lengths.to_csv("AF2_lengths.csv", index=False)
print("✅ Saved residue counts to AF2_lengths.csv")
merged = pd.read_csv("AF2_vs_ESM_comparison.csv")
lengths = pd.read_csv("AF2_lengths.csv")

merged = pd.merge(merged, lengths, on="protein-ID", how="left")
merged.to_csv("AF2_vs_ESM_with_lengths.csv", index=False)
