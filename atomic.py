import os
import pandas as pd
import MDAnalysis as mda
from MDAnalysis.lib.distances import distance_array


af2_folder = "/Users/mk/Downloads/Alphafold/ecolialphafold2"
esm_folder = "/Users/mk/Downloads/Alphafold/ecoli-ESMFold/ecoli-ESMFold-all"
protein_list_csv = "/Users/mk/Downloads/Alphafold/AF2_vs_ESM_with_lengths.csv"
output_csv = "/Users/mk/Downloads/Alphafold/AF2_ESM_native_contact_overlap.csv"

# Load list of proteins
proteins = pd.read_csv(protein_list_csv)["protein-ID"]
results = []



def get_ca_contact_set(universe, cutoff=4.5):
    ca_atoms = universe.select_atoms("name CA")
    coords = ca_atoms.positions
    resids = ca_atoms.resids

    # Compute all pairwise distances
    dists = distance_array(coords, coords)

    # Atom pairs within cutoff (ignore 0-distance self pairs)
    mask = (dists < cutoff) & (dists > 0)

    # Extract contact pairs (unique residue pairs)
    rows, cols = mask.nonzero()
    contact_pairs = set()

    for i, j in zip(rows, cols):
        if resids[i] != resids[j]:
            pair = tuple(sorted((int(resids[i]), int(resids[j]))))
            contact_pairs.add(pair)

    return contact_pairs



for pid in proteins:

    af2_path = os.path.join(af2_folder, f"AF-{pid}-F1-model_v4.pdb.gz")
    esm_path = os.path.join(esm_folder, f"{pid}.pdb")

    # Check files exist
    if not (os.path.exists(af2_path) and os.path.exists(esm_path)):
        print(f"⚠️ Skipping {pid} (missing AF2 or ESM file)")
        continue

    try:
        # Load structures
        u_af2 = mda.Universe(af2_path)
        u_esm = mda.Universe(esm_path)

        # Compute contact sets
        contacts_af2 = get_ca_contact_set(u_af2)
        contacts_esm = get_ca_contact_set(u_esm)

        # Overlap analysis
        intersection = contacts_af2 & contacts_esm
        union = contacts_af2 | contacts_esm
        only_af2 = contacts_af2 - contacts_esm
        only_esm = contacts_esm - contacts_af2

        tp = len(intersection)
        fn = len(only_af2)
        fp = len(only_esm)

        precision = tp / (tp + fp) if (tp + fp) > 0 else 0.0
        recall = tp / (tp + fn) if (tp + fn) > 0 else 0.0
        jaccard = tp / len(union) if len(union) > 0 else 0.0

        # Save result
        results.append({
            "protein-ID": pid,
            "Contacts_AF2": len(contacts_af2),
            "Contacts_ESM": len(contacts_esm),
            "TP_shared_contacts": tp,
            "FP_only_ESM": fp,
            "FN_only_AF2": fn,
            "Precision_ESM_vs_AF2": precision,
            "Recall_ESM_vs_AF2": recall,
            "Jaccard_contact_similarity": jaccard
        })

        print(f"✅ {pid}: Jaccard={jaccard:.3f}, Precision={precision:.3f}, Recall={recall:.3f}")

    except Exception as e:
        print(f"⚠️ Error with {pid}: {e}")



df = pd.DataFrame(results)
df.to_csv(output_csv, index=False)

print(f"\n🎉 DONE! Full native-contact comparison saved to:\n{output_csv}")
