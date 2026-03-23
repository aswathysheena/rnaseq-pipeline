import pandas as pd
import numpy as np
import seaborn as sns
import matplotlib.pyplot as plt
from pathlib import Path
from matplotlib.colors import LinearSegmentedColormap
import sys
from constant import taa_genes, hk_genes
from utils import read_count_file, update_tpm_calculations

def filter_relevant_genes(df, index_col="GeneName"):
    """
    Filter the dataframe to include only HPV, Housekeeping (HK), and TAA genes.
    Assumes the gene names are in the index or a specified column.
    """
    if index_col in df.columns:
        gene_names = df[index_col]
    else:
        gene_names = df.index

    mask = (
        gene_names.str.startswith("HPV", na=False) |
        gene_names.isin(hk_genes) |
        gene_names.isin(taa_genes)
    )
    return df[mask]

def plot_heatmap(matrix, out_path, prefix, title="Gene Expression", ylabel="Samples", xlabel="Genes"):
    """
    Plot and save a heatmap from a gene expression matrix.
    
    Parameters:
    - matrix (DataFrame): Gene expression matrix (genes as rows, samples as columns).
    - out_path (str or Path): Directory to save the output.
    - prefix (str): Prefix for the filename (e.g., 'count' or 'tpm').
    - title (str): Title for the plot.
    """
    if matrix.empty:
        print(f"Warning: No data for {prefix} heatmap. Skipping.")
        return

    # Transpose for Samples (rows) vs Genes (columns) layout
    matrix_t = matrix.T
    
    plt.figure(figsize=(14, 10))
    cmap = LinearSegmentedColormap.from_list("white_blue", ["white", "darkblue"])
    
    sns.heatmap(
        matrix_t,
        cmap=cmap,
        xticklabels=True,
        yticklabels=True,
        cbar_kws={'label': 'Log2(Value + 1)' if "Log2" in title else 'Value'},
        square=True
    )
    
    plt.title(title)
    plt.xlabel(xlabel)
    plt.ylabel(ylabel)
    plt.xticks(rotation=45, ha='right')
    plt.tight_layout()
    
    output_file = Path(out_path) / f"{prefix}_heatmap.png"
    plt.savefig(output_file, dpi=300)
    plt.close()
    print(f"Saved heatmap to {output_file}")

def generate_tpm_matrix(out_dir):
    """
    Collect TPM values from all sample directories and merge into a single matrix.
    """
    star_path = Path(out_dir) / "STAR"
    if not star_path.exists():
        print(f"Error: STAR directory not found at {star_path}")
        return pd.DataFrame()

    all_tpm = []
    sample_ids = [d.name for d in star_path.iterdir() if d.is_dir()]

    for sample in sample_ids:
        tpm_file = star_path / sample / "tpm_values.csv"
        if not tpm_file.exists():
            print(f"Warning: {tpm_file} missing for sample {sample}.")
            continue

        # Using header=0 because utils.py saves with index=False but includes headers
        df = pd.read_csv(tpm_file)
        
        # Filter for relevant genes immediately
        filtered = filter_relevant_genes(df, index_col="GeneName")
        
        # Prepare for merge
        sample_tpm = filtered[["GeneName", "TPM"]].copy()
        sample_tpm.rename(columns={"TPM": sample}, inplace=True)
        all_tpm.append(sample_tpm.set_index("GeneName"))

    if not all_tpm:
        return pd.DataFrame()

    return pd.concat(all_tpm, axis=1)

def main():
    if len(sys.argv) < 2:
        print("Usage: python analysis_utils.py <out_dir>")
        sys.exit(1)

    out_dir = sys.argv[1]
    
    # 0. Ensure TPM calculations are up to date
    print("Updating TPM calculations...")
    update_tpm_calculations(out_dir)
    
    # 1. Process Raw Counts
    print("Processing Raw Counts...")
    try:
        count_df = read_count_file(out_dir)
        if not count_df.empty:
            # Filter genes
            relevant_counts = filter_relevant_genes(count_df)
            # Log2 Transform
            log_counts = np.log2(relevant_counts + 1)
            # Plot
            plot_heatmap(log_counts, out_dir, "count", title="Log2(Count + 1) Expression")
        else:
            print("No count data found.")
    except Exception as e:
        print(f"Error processing counts: {e}")

    # 2. Process TPM Values
    print("Processing TPM Values...")
    try:
        tpm_matrix = generate_tpm_matrix(out_dir)
        if not tpm_matrix.empty:
            # Log2 Transform TPM for visualization consistency
            log_tpm = np.log2(tpm_matrix + 1)
            plot_heatmap(log_tpm, out_dir, "tpm", title="Log2(TPM + 1) Expression")
        else:
            print("No TPM data found.")
    except Exception as e:
        print(f"Error processing TPM: {e}")

if __name__ == "__main__":
    main()