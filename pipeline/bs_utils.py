import subprocess
import csv
from pathlib import Path
from utils import map_samples_to_fastqs

from typing import Dict, List, Any

def parse_samplesheet(samplesheet: str) -> Dict[str, Any]:
    samplesheet_path = Path(samplesheet)
    if not samplesheet_path.exists():
        raise FileNotFoundError(f"SampleSheet not found: {samplesheet}")

    data: Dict[str, Any] = {
        "Header": {},
        "Reads": {},
        "Sequencing_Settings": {},
        "BCLConvert_Settings": {},
        "BCLConvert_Data": [],
        "Cloud_Settings": {},
        "Cloud_Data": []
    }

    current_section = None
    with open(samplesheet, newline="") as f:
        reader = csv.reader(f)
        headers = []
        for row in reader:
            if not row or row[0].startswith("#"):
                continue

            cell = row[0].strip()

            if cell.startswith("[") and cell.endswith("]"):
                current_section = cell.strip("[]")
                headers = []
                continue

            if current_section in ["Header", "Reads", "Sequencing_Settings",
                                   "BCLConvert_Settings", "Cloud_Settings"]:
                if len(row) >= 2:
                    key, value = row[0].strip(), row[1].strip()
                    data[current_section][key] = value
                continue

            if current_section in ["BCLConvert_Data", "Cloud_Data"]:
                if not headers:
                    headers = row
                else:
                    entry = {h: v for h, v in zip(headers, row)}
                    data[current_section].append(entry)

    # ---- Validation ----
    if "RunName" not in data["Header"]:
        raise ValueError("Invalid SampleSheet: missing [Header]/RunName")

    for key in ["AdapterRead1", "AdapterRead2"]:
        if key not in data["BCLConvert_Settings"]:
            raise ValueError(f"Invalid SampleSheet: missing [BCLConvert_Settings]/{key}")

    if not (data["Cloud_Data"] or data["BCLConvert_Data"]):
        raise ValueError("Invalid SampleSheet: missing both [Cloud_Data] and [BCLConvert_Data]")
    return data


def list_project_csv() -> str:
    """Return CSV output of all runs."""
    cmd = ["bs", "list", "project", "-f", "csv"]
    print (cmd)
    result = subprocess.run(cmd, capture_output=True, text=True, check=True)
    return result.stdout

def get_project_id(run_name: str) -> str:
    """Find the project ID from a run name and write the matching row to test.csv."""
    csv_str = list_project_csv()
    reader = csv.DictReader(csv_str.splitlines())
    try:
        for row in reader:
            if row["Name"] == run_name:
                return row

    # If no matching run found
    except:
        raise ValueError(f"Run '{run_name}' not found.")


def download_project_fastqs(project_id, outdir, sample_ids, dry_run: bool = False):
    """
    Download FASTQ files from a project into outdir.

    Parameters:
    - project_id (str): Project ID to download from.
    - outdir (Path): Directory to save downloaded FASTQ files.
    - sample_ids (List[str]): List of sample IDs to verify.
    - dry_run (bool): If True, skip the actual download.

    Returns:
    - Tuple[List[Path], bool]: List of downloaded FASTQ file paths and success flag.
    """
    fastq_dir = outdir / "fastqs"
    fastq_dir.mkdir(parents=True, exist_ok=True)

    cmd = [
        "bs", "download", "project", "--id", project_id,
        "--extension=fastq.gz", "-o", fastq_dir.as_posix()
    ]
    print("Download command:", cmd)
    if dry_run:
        print(f"[DRY-RUN] Would execute: {' '.join(cmd)}")
        return [], True
    subprocess.run(cmd, check=True)  # Uncomment to execute

    # Collect downloaded fastq files
    fastqs = list(fastq_dir.rglob("*.fastq.gz"))

    # Map samples to fastqs
    sample_mapping = map_samples_to_fastqs(sample_ids, fastqs)
    missing_samples = [sample for sample, info in sample_mapping.items() if info["missing"]]

    if missing_samples:
        print("Warning: The following Sample IDs are missing FASTQ files, check demultiplexing.")
        for sample in missing_samples:
            print(f"-- {sample}")
        return [], False
    else:
        return fastqs, True



def s3_fetch_fastqs(root, outdir, dry_run: bool = False):
    '''Fetch FASTQs from S3 path

    Parameters:
    - root (str): S3 path to fetch FASTQs from.
    - dry_run (bool): If True, skip the actual download.
    Returns:
    - List[Path]: List of downloaded FASTQ file paths
    
    '''
    fastq_dir = outdir / "fastqs"
    fastq_dir.mkdir(parents=True, exist_ok=True)
    cmd = [
        "aws", "s3", "cp", root, fastq_dir.as_posix(),
        "--recursive", "--exclude", "*", "--include", "*.fastq.gz"
    ]   
    print (cmd)
    if dry_run:
        print(f"[DRY-RUN] Would execute: {' '.join(cmd)}")
        return [], True
    subprocess.run(cmd, check=True)
    download = True
    if download:

        return list(fastq_dir.rglob("*.fastq.gz")), download 
    else:
        return [], False # recursive glob in case of subfolders

