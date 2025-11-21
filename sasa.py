import os
import gzip
import pandas as pd
import freesasa
import tempfile

# === File paths ===
af2_folder = "/Users/mk/Downloads/Alphafold/ecolialphafold2"
esm_folder = "/Users/mk/Downloads/Alphafold/ecoli-ESMFold/ecoli-ESMFold-all"
protein_list_csv = "/Users/mk/Downloads/Alphafold/AF2_vs_ESM_with_lengths.csv"
output_csv = "/Users/mk/Downloads/Alphafold/AF2_ESM_SASA_freesasa.csv"

# Load proteins
proteins = pd.read_csv(protein_list_csv)
proteins = proteins.iloc[:, 0]  # use first column regardless of name
print(f"🔍 Found {len(proteins)} proteins in list.\n")

results = []

def compute_sasa_with_freesasa(pdb_path):
    """Compute total SASA (Å²) using FreeSASA with safe PDB parsing."""
    try:
        # Read and clean PDB content
        if pdb_path.endswith(".gz"):
            with gzip.open(pdb_path, "rt") as f:
                pdb_text = f.read()
        else:
            with open(pdb_path, "r") as f:
                pdb_text = f.read()
        
        # Clean up PDB text - remove problematic lines
        lines = []
        for line in pdb_text.split('\n'):
            # Keep only ATOM and HETATM lines, and TER
            if line.startswith(('ATOM', 'HETATM', 'TER')):
                lines.append(line)
        
        cleaned_pdb = '\n'.join(lines)
        
        # Write to temporary file (FreeSASA works best with files)
        with tempfile.NamedTemporaryFile(mode='w', suffix='.pdb', delete=False) as tmp:
            tmp.write(cleaned_pdb)
            tmp_path = tmp.name
        
        try:
            # Compute SASA from temporary file
            structure = freesasa.Structure(tmp_path)
            result = freesasa.calc(structure)
            return result.totalArea()
        finally:
            # Clean up temporary file
            os.unlink(tmp_path)
            
    except Exception as e:
        print(f"❌ Error computing SASA for {os.path.basename(pdb_path)}: {e}")
        return None

# Process each protein
for idx, pid in enumerate(proteins, 1):
    af2_path = os.path.join(af2_folder, f"AF-{pid}-F1-model_v4.pdb.gz")
    esm_path = os.path.join(esm_folder, f"{pid}.pdb")
    
    if not os.path.exists(af2_path):
        # Skip if only CIF exists
        cif_path = os.path.join(af2_folder, f"AF-{pid}-F1-model_v4.cif.gz")
        if os.path.exists(cif_path):
            print(f"⚠️ Skipping {pid}: only CIF file available.")
        else:
            print(f"⚠️ Skipping {pid}: no AlphaFold2 model found.")
        continue
    
    if not os.path.exists(esm_path):
        print(f"⚠️ Skipping {pid}: no ESMFold model found.")
        continue
    
    print(f"[{idx}/{len(proteins)}] Processing {pid}...", end=" ")
    
    sasa_af2 = compute_sasa_with_freesasa(af2_path)
    sasa_esm = compute_sasa_with_freesasa(esm_path)
    
    if sasa_af2 is None or sasa_esm is None:
        print(f"⚠️ Failed")
        continue
    
    results.append({
        "protein_ID": pid,
        "SASA_AF2": sasa_af2,
        "SASA_ESM": sasa_esm,
        "ΔSASA": sasa_esm - sasa_af2,
        "ΔSASA_percent": ((sasa_esm - sasa_af2) / sasa_af2) * 100
    })
    
    print(f"✅ AF2={sasa_af2:.1f} Ų, ESM={sasa_esm:.1f} Ų, Δ={sasa_esm - sasa_af2:.1f} Ų")

# === Save results ===
df = pd.DataFrame(results)

if df.empty:
    print("\n⚠️ No SASA results computed. Check file paths or formats.")
else:
    df.to_csv(output_csv, index=False)
    print(f"\n✅ SASA results saved to {output_csv}")
    print(f"\n📊 Summary statistics:")
    print(df.describe())
    print(f"\n📈 Mean ΔSASA: {df['ΔSASA'].mean():.2f} Ų")
    print(f"📈 Mean ΔSASA%: {df['ΔSASA_percent'].mean():.2f}%")