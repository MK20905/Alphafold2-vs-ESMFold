import pandas as pd
import matplotlib.pyplot as plt

af2 = pd.read_csv("alphafold2_pLDDT_summary.csv")   # AlphaFold2 data
esm = pd.read_csv("/Users/mk/Downloads/ecoli-ESMFold/ecoli-pLDDT.csv")                # ESMFold data


mean_af2 = af2["pLDDT"].mean()
mean_esm = esm["pLDDT"].mean()

print("=== Overall Mean Confidence ===")
print(f"AlphaFold2 mean pLDDT: {mean_af2:.2f}")
print(f"ESMFold mean pLDDT:    {mean_esm:.2f}")
print(f"Difference (AF2 - ESM): {mean_af2 - mean_esm:.2f}\n")


merged = pd.merge(af2, esm, on="protein-ID", suffixes=("_AF2", "_ESM"))


merged["ΔpLDDT"] = merged["pLDDT_AF2"] - merged["pLDDT_ESM"]
merged["Mean_Both"] = (merged["pLDDT_AF2"] + merged["pLDDT_ESM"]) / 2


print("=== Matched Proteins Summary ===")
print("Total matched proteins:", len(merged))
print("Mean ΔpLDDT (AF2 - ESM):", merged["ΔpLDDT"].mean())
print("Standard deviation of ΔpLDDT:", merged["ΔpLDDT"].std())


merged.to_csv("AF2_vs_ESM_comparison.csv", index=False)
print("\n✅ Comparison file saved as 'AF2_vs_ESM_comparison.csv'")
print(merged.head())



# Scatter plot: AF2 vs ESMFold
plt.figure(figsize=(6,6))
plt.scatter(merged["pLDDT_AF2"], merged["pLDDT_ESM"], alpha=0.7)
plt.plot([0,100], [0,100], "r--", label="Equal confidence line")
plt.xlabel("AlphaFold2 mean pLDDT")
plt.ylabel("ESMFold mean pLDDT")
plt.title("AlphaFold2 vs ESMFold Confidence Scores")
plt.legend()
plt.grid(True, alpha=0.3)
plt.show()

# Histogram of ΔpLDDT
plt.figure(figsize=(6,4))
plt.hist(merged["ΔpLDDT"], bins=20, color="skyblue", edgecolor="black")
plt.xlabel("ΔpLDDT (AF2 - ESMFold)")
plt.ylabel("Number of Proteins")
plt.title("Distribution of Confidence Differences (AF2 - ESMFold)")
plt.grid(True, alpha=0.3)
plt.show()

# === Continue your analysis ===

# Histogram: Both models on the same axes
plt.figure(figsize=(7,5))
plt.hist(merged["pLDDT_AF2"], bins=20, alpha=0.6, label="AlphaFold2", color="navy")
plt.hist(merged["pLDDT_ESM"], bins=20, alpha=0.6, label="ESMFold", color="orange")
plt.xlabel("Mean pLDDT")
plt.ylabel("Number of Proteins")
plt.title("Distribution of Confidence Scores (AF2 vs ESMFold)")
plt.legend()
plt.grid(True, alpha=0.3)
plt.show()
