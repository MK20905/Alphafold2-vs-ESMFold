import os
import gzip
import pandas as pd
import MDAnalysis as mda
from MDAnalysis.analysis import align, rms

# === File paths ===
af2_folder = "/Users/mk/Downloads/Alphafold/ecolialphafold2"
esm_folder = "/Users/mk/Downloads/Alphafold/ecoli-ESMFold/ecoli-ESMFold-all"

output_csv = "/Users/mk/Downloads/Alphafold/AF2_ESM_RMSD_results.csv"

# Load protein list
proteins = pd.read_csv("/Users/mk/Downloads/Alphafold/AF2_vs_ESM_with_lengths.csv")["protein-ID"]

results = []

for pid in proteins:
    af2_path = os.path.join(af2_folder, f"AF-{pid}-F1-model_v4.pdb.gz")
    esm_path = os.path.join(esm_folder, f"{pid}.pdb")

    if not os.path.exists(af2_path) or not os.path.exists(esm_path):
        print(f"⚠️ Skipping {pid}: file missing")
        continue

    try:
        u_af2 = mda.Universe(af2_path)
        u_esm = mda.Universe(esm_path)

        sel_af2 = u_af2.select_atoms("backbone")
        sel_esm = u_esm.select_atoms("backbone")

        aligner = align.AlignTraj(u_esm, u_af2, select="backbone", in_memory=True)
        aligner.run()

        rmsd_value = rms.rmsd(sel_esm.positions, sel_af2.positions)
        results.append({"protein-ID": pid, "RMSD": rmsd_value})
        print(f"✅ {pid}: RMSD = {rmsd_value:.2f} Å")

    except Exception as e:
        print(f"❌ {pid}: {e}")
        continue

df_rmsd = pd.DataFrame(results)

if df_rmsd.empty:
    print("⚠️ No RMSD data computed. Check file paths or alignment issues.")
else:
    df_rmsd.to_csv(output_csv, index=False)
    print(f"✅ RMSD results saved to {output_csv}")
    print(df_rmsd.describe())