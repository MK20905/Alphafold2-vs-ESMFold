# AlphaFold2 vs ESMFold Benchmark

## Overview

This project benchmarks **AlphaFold2** and **ESMFold** protein structure predictions using confidence scores and structural comparison metrics. The goal is to evaluate how the two models differ in prediction confidence, structural similarity, residue-level contacts, solvent accessibility, and potential geometry quality.

AlphaFold2 is widely known for high-accuracy protein structure prediction, while ESMFold is designed for faster large-scale structure generation. This project explores the trade-off between **accuracy, confidence, and speed-oriented scalability** by comparing predicted structures across a large protein dataset.

## Research Question

How do AlphaFold2 and ESMFold compare in terms of:

- Mean pLDDT confidence scores
- Structural similarity after alignment
- RMSD between predicted structures
- Solvent-accessible surface area
- Native contact overlap
- Protein length effects
- Atomic clash differences

## Project Motivation

Protein structure prediction is important for computational biology, drug discovery, molecular modeling, and large-scale protein annotation. Although AlphaFold2 is often treated as a high-confidence prediction standard, ESMFold provides a faster alternative that may be useful for high-throughput screening.

This project investigates when AlphaFold2 may be preferable for precision-focused analysis and when ESMFold may be useful for faster large-scale workflows.

## Dataset

The project compares predicted protein structures from:

- **AlphaFold2 predicted structures**
- **ESMFold predicted structures**
- Protein-level summary CSV files containing confidence scores and structural metrics
- Matched protein IDs used to compare the same protein across both models

The analysis includes proteins from bacterial and yeast datasets, including *E. coli* proteins.

## Methods

### 1. pLDDT Confidence Score Comparison

Mean pLDDT scores were extracted and compared between AlphaFold2 and ESMFold. The project calculates:

- AlphaFold2 mean pLDDT
- ESMFold mean pLDDT
- Difference in confidence score: `ΔpLDDT = pLDDT_AF2 - pLDDT_ESM`
- Overall confidence score distributions
- Scatter plots comparing AlphaFold2 and ESMFold confidence

### 2. Protein Length Analysis

Protein lengths were calculated by counting CA atoms in AlphaFold2 PDB files. The merged dataset was then grouped into length bins to evaluate whether model confidence changes across different protein sizes.

This analysis helps determine whether shorter or longer proteins show different AlphaFold2 vs ESMFold confidence patterns.

### 3. RMSD Structural Alignment

Backbone atoms from AlphaFold2 and ESMFold structures were aligned using MDAnalysis. RMSD was then calculated after alignment to measure structural difference between the two predictions.

RMSD provides a structural distance metric showing how similar or different the two predicted 3D structures are.

### 4. SASA Comparison

Solvent-accessible surface area was calculated using FreeSASA. For each matched protein, the project computes:

- AlphaFold2 SASA
- ESMFold SASA
- Difference in SASA: `ΔSASA = SASA_ESM - SASA_AF2`
- Percent SASA difference

This helps compare whether predicted structures differ in surface exposure and compactness.

### 5. Native Contact Overlap

CA-atom contact maps were generated for both AlphaFold2 and ESMFold structures. Contacts were defined using a distance cutoff, then compared using:

- Shared contacts
- Contacts only found in AlphaFold2
- Contacts only found in ESMFold
- Precision
- Recall
- Jaccard contact similarity

This analysis measures how similarly the two models predict residue-residue contact patterns.

### 6. Atomic Clash Analysis

Atomic clashes were counted by calculating pairwise distances between non-hydrogen atoms. The project compares:

- AlphaFold2 clash count
- ESMFold clash count
- Difference in clash count: `ΔClashes = Clashes_ESM - Clashes_AF2`

This helps identify possible structural quality differences between models.

## Tech Stack

- Python
- Pandas
- NumPy
- Matplotlib
- MDAnalysis
- FreeSASA
- Gzip
- Protein structure analysis
- Bioinformatics data processing

## Repository Structure

```bash
AlphaFold2-vs-ESMFold/
│── Alphafold 2.py
│── comparsion.py
│── length.py
│── bin.py
│── RMSD.py
│── sasa.py
│── atomic.py
│── class.py
│── alphafold2_pLDDT_summary.csv
│── alphafold2_pLDDT_summary12.csv
│── AF2_vs_ESM_comparison.csv
│── AF2_vs_ESM_with_lengths.csv
│── AF2_lengths.csv
│── AF2_ESM_RMSD_results.csv
│── AF2_ESM_SASA_freesasa.csv
│── AF2_ESM_native_contact_overlap.csv
│── AF2_ESM_length_bin_summary.csv
│── AF2_ESM_clashes.csv
│── README.md
```

## Key Output Files

| File | Description |
|---|---|
| `alphafold2_pLDDT_summary.csv` | AlphaFold2 mean pLDDT summary by protein |
| `AF2_vs_ESM_comparison.csv` | Merged AlphaFold2 vs ESMFold pLDDT comparison |
| `AF2_vs_ESM_with_lengths.csv` | Comparison file with protein length added |
| `AF2_lengths.csv` | Protein residue length data |
| `AF2_ESM_length_bin_summary.csv` | pLDDT comparison grouped by protein length bins |
| `AF2_ESM_RMSD_results.csv` | RMSD results after structural alignment |
| `AF2_ESM_SASA_freesasa.csv` | SASA comparison between AlphaFold2 and ESMFold |
| `AF2_ESM_native_contact_overlap.csv` | Contact map overlap metrics |
| `AF2_ESM_clashes.csv` | Atomic clash comparison results |

## Installation

Install the required Python packages:

```bash
pip install pandas numpy matplotlib MDAnalysis freesasa
```

If `freesasa` does not install directly, try:

```bash
conda install -c conda-forge freesasa
```

## How to Run

### 1. Extract AlphaFold2 pLDDT Scores

```bash
python "Alphafold 2.py"
```

This extracts mean pLDDT confidence scores from AlphaFold2 `.pdb.gz` files.

### 2. Compare AlphaFold2 and ESMFold Confidence Scores

```bash
python comparsion.py
```

This creates the merged comparison file and visualizes pLDDT score differences.

### 3. Add Protein Lengths

```bash
python length.py
```

This counts CA atoms to estimate protein length and merges length data into the comparison dataset.

### 4. Analyze Confidence by Protein Length Bin

```bash
python bin.py
```

This groups proteins by length and compares mean pLDDT scores across bins.

### 5. Calculate RMSD

```bash
python RMSD.py
```

This aligns AlphaFold2 and ESMFold structures and calculates RMSD values.

### 6. Calculate SASA

```bash
python sasa.py
```

This calculates solvent-accessible surface area for AlphaFold2 and ESMFold structures using FreeSASA.

### 7. Calculate Native Contact Overlap

```bash
python atomic.py
```

This compares CA-contact overlap between AlphaFold2 and ESMFold structures.

### 8. Calculate Atomic Clashes

```bash
python class.py
```

This compares atomic clash counts between AlphaFold2 and ESMFold structures.

## Results Summary

This project found that AlphaFold2 generally produced higher confidence predictions based on pLDDT scores, while ESMFold remains useful for faster high-throughput protein structure screening. Structural comparison metrics such as RMSD, SASA, contact overlap, and clash counts provide additional evidence for how the two models differ beyond confidence scores alone.

Overall, the analysis suggests:

- AlphaFold2 is stronger for precision-focused structural prediction.
- ESMFold is useful when speed and scalability are important.
- pLDDT confidence comparison should be combined with structural metrics.
- Protein length may influence confidence differences between models.
- Contact overlap and RMSD provide deeper insight into structural similarity.

## Visualizations

The project generates several plots, including:

- AlphaFold2 vs ESMFold pLDDT scatter plot
- Histogram of confidence score differences
- Overlaid pLDDT confidence distributions
- Confidence comparison by protein length bin
- ΔpLDDT trend across protein length bins

## Skills Demonstrated

- Bioinformatics data analysis
- Protein structure comparison
- Scientific machine learning evaluation
- Python data processing
- Structural biology metrics
- Statistical comparison
- Data visualization
- Large-scale model benchmarking

## Future Improvements

- Add paired statistical tests for all comparison metrics
- Add confidence intervals for pLDDT, RMSD, SASA, and contact overlap
- Create a dashboard for interactive model comparison
- Add support for more organisms and larger datasets
- Refactor scripts into reusable functions
- Add command-line arguments for file paths
- Add automated report generation
- Include publication-quality figures

## Author

**Khang Do Minh Le**  
Applied Data Science Student, Penn State University  
GitHub: [MK20905](https://github.com/MK20905)
