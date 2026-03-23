import re
import subprocess
from pathlib import Path
from typing import Dict, Any
import pandas as pd
from collections import defaultdict
import sys, re
from constant import taa_genes, hk_genes
import config

def ensure_dependency(s3_uri: str, local_path: Path, is_dir: bool = False, dry_run: bool = False):
    """
    Ensure a dependency exists locally. If not, download it from S3.
    """

    print(f"Checking dependency at: {local_path.absolute()}")
    if local_path.exists():
        if is_dir:
             # Check if it's the STAR directory and if the actual binary exists
             import config
             if "STAR" in s3_uri and not config.LOCAL_STAR_BIN.exists():
                 print(f"Directory {local_path} exists but binary is missing - re-downloading...")
             else:
                 print(f"Dependency already exists: {local_path}")
                 return True
        else:
            print(f"Dependency already exists: {local_path}")
            return True

    print(f"Downloading dependency from {s3_uri} to {local_path}...")
    local_path.parent.mkdir(parents=True, exist_ok=True)
    
    cmd = ["aws", "s3", "cp", s3_uri, local_path.as_posix()]
    print (cmd)
    if is_dir:
        cmd.append("--recursive")
    
    if dry_run:
        print(f"[DRY-RUN] Would execute: {' '.join(cmd)}")
        # If it's the STAR binary, we still want to simulate success
        return True

    try:
        subprocess.run(cmd, check=True)
        print(f"Successfully downloaded {local_path}")
        
        # Ensure the binary is executable
        # Use config.LOCAL_STAR_BIN if it exists or check for the binary path
        import config
        star_bin_path = config.LOCAL_STAR_BIN
        if star_bin_path.exists():
             star_bin_path.chmod(0o755)
             print(f"Set permissions for: {star_bin_path}")

        return True
    except subprocess.CalledProcessError as e:
        print(f"Error downloading dependency: {e}")
        return False

def get_gene_lengths_from_gtf_include_exons(gtf_file):
    """
    Extract gene lengths from GTF, summing exon lengths (works for custom genes too).
    """
    gene_exons = defaultdict(list)
    
    with open(gtf_file, "r") as f:
        for line in f:
            if line.startswith("#"):
                continue
            fields = line.strip().split("\t")
            feature_type = fields[2]
            
            # Only consider features with coordinates
            if feature_type not in ["exon", "transcript", "gene"]:
                continue
            
            start = int(fields[3])
            end = int(fields[4])
            
            # Parse attributes
            attr_field = fields[8]
            attr_parts = [x.strip() for x in attr_field.split(";") if x.strip()]
            attr_dict = {}
            for part in attr_parts:
                key_value = part.split(" ", 1)
                if len(key_value) == 2:
                    key, value = key_value
                    attr_dict[key] = value.replace('"', '').strip()
            
            gene_id = attr_dict.get("gene_name")
            if gene_id:
                gene_exons[gene_id].append((start, end))
    
    # Merge overlapping regions for each gene
    gene_lengths = {}
    for gene_id, intervals in gene_exons.items():
        intervals.sort()
        merged = []
        for start, end in intervals:
            if not merged:
                merged.append([start, end])
            else:
                last = merged[-1]
                if start <= last[1]:
                    last[1] = max(last[1], end)
                else:
                    merged.append([start, end])
        length = sum(end - start + 1 for start, end in merged)
        gene_lengths[gene_id] = length
    print (gene_lengths)
    return gene_lengths


def map_samples_to_fastqs(sample_ids: set, fastq_files: list) -> Dict[str, Dict[str, Any]]:
    """
    Map each Sample_ID to its corresponding R1/R2 fastq paths and flag missing files.

    Args:
        sample_ids (set): Set of Sample_IDs from the SampleSheet.
        outdir (Path): Directory containing FASTQ files.

    Returns:
        Dict[str, Dict[str, Any]]: Mapping Sample_ID -> {'R1': Path or None, 'R2': Path or None, 'missing': bool}
    """
    filename_to_path = {f.name: f for f in fastq_files}
    print (filename_to_path)
    result = {}
    for sample_id in sample_ids:
                # Look for filenames starting with sample_id and containing _R1_ or _R2_
        r1_path = next((f for f in fastq_files if f.name.startswith(sample_id) and "_R1_" in f.name), None)
        r2_path = next((f for f in fastq_files if f.name.startswith(sample_id) and "_R2_" in f.name), None)
        missing = not (r1_path and r2_path)
        result[sample_id] = {
            "R1": r1_path,
            "R2": r2_path,
            "missing": missing
        }

    return result

def add_gene_names_to_counts(readcount_df):
    """
    Add gene names to the read count DataFrame based on the GTF file.

    Parameters:
    - readcount_df (DataFrame): DataFrame containing read counts with 'GeneID' as index.

    Returns:
    - DataFrame: Updated DataFrame with an additional 'Gene_name' column.
    """
    gene_names = {}
    
    with open(config.LOCAL_GTF_FILE, "r") as f:
        for line in f:
            if line.startswith("#"):
                continue
            fields = line.strip().split("\t")
            if len(fields) < 9:
                continue
            attributes = fields[8]
            match1 = re.search(r'gene_id "([^"]+)"', attributes)
            gene_id = match1.group(1) if match1 else None
            match2 = re.search(r'gene_name "([^"]+)"', attributes)
            gene_name = match2.group(1) if match2 else gene_id
            gene_names[gene_id] = gene_name

    readcount_df["GeneName"] = readcount_df["GeneID"].map(gene_names)    
    return readcount_df


def compute_tpm(counts_df, out_dir, sample, gene_lengths):
    """
    Compute TPM for a STAR ReadsPerGene.out.tab file using provided gene lengths.
 
    Args:
        count_file (str): Path to STAR ReadsPerGene.out.tab file.
        label (str): Column label for TPM values.
        gene_lengths (dict, optional): Dictionary {gene_id: length_in_bp}.
                                       If None, raw counts are returned.
    
    Returns:
        pd.Series: TPM values indexed by gene_id.
    """
    star_path = Path(out_dir) / "STAR"
    # BEGIN:  
    counts_df = counts_df.reset_index()
    counts_df["length_bp"] = counts_df["GeneName"].map(gene_lengths)
    #counts_df["length_bp"] = counts_df["GeneName"].map(gene_lengths)
    # counts_df = counts_df.dropna(subset=["length_bp"])  # drop if no length
    counts_df = counts_df[(counts_df["length_bp"].notna()) & (counts_df["length_bp"] != 0)]
    # Convert to kilobases
    counts_df["length_kb"] = counts_df["length_bp"] / 1000
    
    # RPK
    counts_df["RPK"] = counts_df["StrandedRev"] / counts_df["length_kb"]
   
    # Scaling factor
    scaling_factor = counts_df["RPK"].sum() / 1e6

    # TPM
    counts_df["TPM"] = counts_df["RPK"] / scaling_factor

    print (counts_df)
    counts_df.to_csv(f"{star_path}/{sample}/tpm_values.csv", index=False)
        
    return 

def read_count_file(out_dir):
    star_path = Path(out_dir) / "STAR"

    # List all subdirectories as sample IDs
    sample_ids = [d.name for d in star_path.iterdir() if d.is_dir()]
    all_counts = []

    gene_lengths = get_gene_lengths_from_gtf_include_exons(config.LOCAL_GTF_FILE)

    for sample in sample_ids:
        f = star_path / sample / "ReadsPerGene.out.tab"
        if not f.exists():
            print(f"Warning: {f} does not exist, skipping.")
            continue
        # Read STAR file
        df = pd.read_csv(f, sep="\t", header=None,
                         names=["GeneID", "Unstranded", "StrandedFwd", "StrandedRev"])
        df['GeneID'] = df['GeneID'].str.split('\t').str[0]
        
        modified_df = add_gene_names_to_counts(df)
        if modified_df.empty:
            print(f"Warning: No valid count data found in {f}, skipping.")
            pass
        else:
            counts = modified_df[["GeneName", "StrandedRev"]].copy()
            counts.rename(columns={"StrandedRev": sample}, inplace=True)
            
            #all_counts.append(counts.set_index("GeneID"))
            all_counts.append(counts.set_index("GeneName"))

    if not all_counts:
        print("Warning: No valid count data found across all samples.")
        return pd.DataFrame()

    if len(all_counts) == 1:
        merged_df = all_counts[0]
    else:
        merged_df = pd.concat(all_counts, axis=1)


def update_tpm_calculations(out_dir):
    """
    Iterate through all samples in the output directory and generate tpm_values.csv files.
    """
    star_path = Path(out_dir) / "STAR"
    if not star_path.exists():
        print(f"Error: STAR directory not found at {star_path}")
        return

    sample_ids = [d.name for d in star_path.iterdir() if d.is_dir()]
    gene_lengths = get_gene_lengths_from_gtf_include_exons(config.LOCAL_GTF_FILE)

    for sample in sample_ids:
        f = star_path / sample / "ReadsPerGene.out.tab"
        if not f.exists():
            continue
            
        df = pd.read_csv(f, sep="\t", header=None,
                         names=["GeneID", "Unstranded", "StrandedFwd", "StrandedRev"])
        df['GeneID'] = df['GeneID'].str.split('\t').str[0]
        modified_df = add_gene_names_to_counts(df)
        
        if not modified_df.empty:
            compute_tpm(modified_df, out_dir, sample, gene_lengths)
            print(f"Updated TPM for sample: {sample}")

