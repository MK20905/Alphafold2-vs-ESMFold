import pandas as pd
import matplotlib.pyplot as plt

df = pd.read_csv("/Users/mk/Downloads/Alphafold/AF2_vs_ESM_with_lengths.csv")

bins = list(range(0, 2200, 200))
labels = [f"{b+1}-{b+200}" for b in bins[:-1]]
df["length_bin"] = pd.cut(df["length"], bins=bins, labels=labels, right=True)

bin_stats = (
    df.groupby("length_bin")[["pLDDT_AF2", "pLDDT_ESM", "ΔpLDDT"]]
    .agg(["mean", "std", "count"])
    .reset_index()
)
bin_stats.columns = ["length_bin", "pLDDT_AF2_mean", "pLDDT_AF2_std", "pLDDT_AF2_count",
                     "pLDDT_ESM_mean", "pLDDT_ESM_std", "pLDDT_ESM_count",
                     "ΔpLDDT_mean", "ΔpLDDT_std", "ΔpLDDT_count"]
bin_stats = bin_stats.dropna(subset=["pLDDT_AF2_mean"])

bin_stats.to_csv("/Users/mk/Downloads/Alphafold/AF2_ESM_length_bin_summary.csv", index=False)
print("✅ Saved summary to AF2_ESM_length_bin_summary.csv")

plt.figure(figsize=(6,6))
plt.scatter(bin_stats["pLDDT_AF2_mean"], bin_stats["pLDDT_ESM_mean"], color="purple", s=70)
plt.plot([0,100],[0,100],"r--")
plt.xlabel("AlphaFold2 mean pLDDT (binned)")
plt.ylabel("ESMFold mean pLDDT (binned)")
plt.title("AlphaFold2 vs ESMFold Confidence (by Length Bin)")
plt.grid(True, alpha=0.3)
plt.tight_layout()
plt.show()

plt.figure(figsize=(10,5))
width = 0.35
x = range(len(bin_stats))
plt.bar(x, bin_stats["pLDDT_AF2_mean"], width, label="AlphaFold2", color="navy")
plt.bar([i + width for i in x], bin_stats["pLDDT_ESM_mean"], width, label="ESMFold", color="orange")
plt.xticks([i + width / 2 for i in x], bin_stats["length_bin"], rotation=45)
plt.ylabel("Mean pLDDT per Bin")
plt.title("Confidence Comparison by Protein Length")
plt.legend()
plt.grid(True, alpha=0.3)
plt.tight_layout()
plt.show()

plt.figure(figsize=(8,5))
plt.plot(bin_stats["length_bin"], bin_stats["ΔpLDDT_mean"], marker="o", color="teal")
plt.fill_between(bin_stats["length_bin"],
                 bin_stats["ΔpLDDT_mean"] - bin_stats["ΔpLDDT_std"],
                 bin_stats["ΔpLDDT_mean"] + bin_stats["ΔpLDDT_std"],
                 color="teal", alpha=0.2)
plt.xticks(rotation=45)
plt.ylabel("ΔpLDDT (AF2 - ESM)")
plt.title("Change in Confidence Difference by Protein Length")
plt.grid(True, alpha=0.3)
plt.tight_layout()
plt.show()
