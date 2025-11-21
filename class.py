import os
import numpy as np
import pandas as pd
import MDAnalysis as mda
from MDAnalysis.lib.distances import distance_array
import warnings
warnings.filterwarnings("ignore", category=UserWarning, module="MDAnalysis")

af2_folder = "/Users/mk/Downloads/Alphafold/ecolialphafold2"
esm_folder = "/Users/mk/Downloads/Alphafold/ecoli-ESMFold/ecoli-ESMFold-all"
protein_csv = "/Users/mk/Downloads/Alphafold/AF2_vs_ESM_with_lengths.csv"
output_csv = "/Users/mk/Downloads/Alphafold/AF2_ESM_clashes.csv"

proteins = pd.read_csv(protein_csv)["protein-ID"]
results = []

def count_clashes(universe, threshold=1.0):
    atoms = universe.select_atoms("not name H*")  # skip hydrogens
    coords = atoms.positions
    dists = distance_array(coords, coords)
    np.fill_diagonal(dists, np.inf)
    return int((dists < threshold).sum() / 2)

for pid in proteins:
    af2 = os.path.join(af2_folder, f"AF-{pid}-F1-model_v4.pdb.gz")
    esm = os.path.join(esm_folder, f"{pid}.pdb")
    if not (os.path.exists(af2) and os.path.exists(esm)):
        print(f"⚠️ Skipping {pid}: missing file")
        continue
    try:
        u_af2 = mda.Universe(af2)
        u_esm = mda.Universe(esm)
        results.append({
            "protein-ID": pid,
            "Clashes_AF2": count_clashes(u_af2),
            "Clashes_ESM": count_clashes(u_esm)
        })
        print(f"✅ {pid}: Clash count done")
    except Exception as e:
        print(f"❌ {pid}: {e}")

df = pd.DataFrame(results)
df["ΔClashes"] = df["Clashes_ESM"] - df["Clashes_AF2"]
df.to_csv(output_csv, index=False)
print(f"\n✅ Clash results saved to {output_csv}")
