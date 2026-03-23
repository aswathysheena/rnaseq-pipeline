import subprocess
import json
from pathlib import Path

def pipeline(samples_file, samples: list, fastq_dir: Path, out_dir: Path, genome_dir: Path, gtf_file: Path,
        threads: int = 16, mem: str = "64GB",  time: str= "12:00:00", log_dir=Path("logs"),
        star_bin: Path = Path("STAR"), dry_run: bool = False, slurm: bool = False):

    out_dir.mkdir(parents=True, exist_ok=True)
    log_dir.mkdir(parents=True, exist_ok=True)
    
    config_data = {
        "samples_file": Path(samples_file).absolute().as_posix(),
        "out_dir": out_dir.absolute().as_posix(),
        "genome_dir": genome_dir.absolute().as_posix(),
        "gtf_file": Path(gtf_file).absolute().as_posix(),
        "star_bin": star_bin.absolute().as_posix(),
        "threads": threads,
        "memory": mem,
        "time": time,
        "log_dir": log_dir.absolute().as_posix()
    }
    
    config_path = Path("config.json")
    with config_path.open("w") as f:
        json.dump(config_data, f, indent=4)
        
    snakefile_path = Path(__file__).parent / "Snakefile"
    
    snakemake_cmd = [
        "snakemake", 
        "-s", snakefile_path.as_posix(),
        "--cores", str(threads),
        "--configfile", config_path.as_posix()
    ]

    if slurm:
        # Template for cluster submission. Resources like threads are injected by snakemake.
        cluster_cmd = f"sbatch --cpus-per-task={{threads}} --mem={mem} --time={time} --output={log_dir.as_posix()}/slurm-%j.out"
        snakemake_cmd.extend([
            "--cluster", cluster_cmd,
            "--jobs", "100",  # Max number of simultaneous jobs
            "--latency-wait", "60" # Wait for filesystem sync
        ])
    
    if dry_run:
        snakemake_cmd.append("-n")
        print(f"[DRY-RUN] Activating Snakemake Dry-Run: {' '.join(snakemake_cmd)}")
        subprocess.run(snakemake_cmd, check=True)
        return

    print(f"Executing: {' '.join(snakemake_cmd)}")
    subprocess.run(snakemake_cmd, check=True)

    return 




# def check_logs(dir: str, sample_ids:list):
#     for d in sorted(p for p in root.iterdir() if p.is_dir()):
#         log = d / filename

#         if not log.exists():
#             print(f"{d.name}: Missing {filename}")
#             continue

#         try:
#             size = log.stat().st_size
#         except OSError as e:
#             print(f"{d.name}: Error reading file size ({e})")

