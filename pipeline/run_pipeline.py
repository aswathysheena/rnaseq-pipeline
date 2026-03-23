import argparse
import sys, re
from pathlib import Path
from bs_utils import get_project_id,download_project_fastqs, parse_samplesheet, s3_fetch_fastqs
from align_utils import pipeline
#from heatmap_utils import generate_heatmap
from utils import map_samples_to_fastqs, read_count_file, ensure_dependency, update_tpm_calculations
import config

def main():
    parser = argparse.ArgumentParser()
    #parser.add_argument("-r", "--run", nargs="+", required=True, help="BaseSpace run name")
    parser.add_argument("-i", "--samplesheet", type=str, required=False, help="Illumina samplesheet for the run")
    parser.add_argument("-r", "--root", type=str, required=False, help="S3 file location to find the sample to run eg: s3://your-bucket/path/to/fastqs/")
    parser.add_argument("-s", "--samples", type=str, required=False, help="sample name to run , make sure the fatsqs are present in the out_dir/fastqs folder, This often helps relauncing in complete samples")

    parser.add_argument("-d", "--input_dir", type=str, required=False,
                    help="Base input directory containing fastqs and other data.")

    parser.add_argument(
        "-g", "--genome_dir",
        required=False,  # no longer strictly required since default exists
        default=config.LOCAL_GENOME_DIR.as_posix(),
        help="STAR genome index (default: %(default)s)"
    )

    parser.add_argument(
        "-o", "--out_dir",
        type=str, 
        required=False, 
        default="out_dir",
        help="Output directory"
    )
    parser.add_argument("--threads", type=int, default=16)
    parser.add_argument("--mem", type=str, default="64GB")
    parser.add_argument("--time", type=str, default="12:00:00")
    parser.add_argument("--star_bin", type=str, required=False, help="Path to local STAR binary (skips S3 download)")
    parser.add_argument("--gtf_file", type=str, required=False, help="Path to local GTF file (skips S3 download)")
    parser.add_argument("--slurm", action="store_true", help="Enable SLURM cluster submission for each Snakemake job")
    parser.add_argument("-n", "--dry-run", action="store_true", help="Perform a dry run (show commands but don't execute)")
    args = parser.parse_args()

    # --- Ensure Dependencies (now after parsing) ---
    print("Checking dependencies...")
    
    if args.star_bin:
        config.LOCAL_STAR_BIN = Path(args.star_bin)
        if not config.LOCAL_STAR_BIN.exists() and not args.dry_run:
            print(f"Error: Provided STAR binary does not exist at {args.star_bin}")
            sys.exit(1)
    else:
        ensure_dependency(config.S3_STAR_DIR, config.BIN_DIR / "STAR", is_dir=True, dry_run=args.dry_run)

    if Path(args.genome_dir).absolute() != config.LOCAL_GENOME_DIR.absolute():
        config.LOCAL_GENOME_DIR = Path(args.genome_dir)
        if not config.LOCAL_GENOME_DIR.exists() and not args.dry_run:
            print(f"Error: Provided genome directory does not exist at {args.genome_dir}")
            sys.exit(1)
    else:
        ensure_dependency(config.S3_GENOME_DIR, config.LOCAL_GENOME_DIR, is_dir=True, dry_run=args.dry_run)

    if args.gtf_file:
        config.LOCAL_GTF_FILE = Path(args.gtf_file)
        if not config.LOCAL_GTF_FILE.exists() and not args.dry_run:
            print(f"Error: Provided GTF file does not exist at {args.gtf_file}")
            sys.exit(1)
    else:
        ensure_dependency(config.S3_GTF_FILE, config.LOCAL_GTF_FILE, dry_run=args.dry_run)

    out_dir = Path(args.out_dir)
    genome_dir = Path(args.genome_dir)
    threads = args.threads
    mem = args.mem
    time = args.time
    out_dir.mkdir(parents=True, exist_ok=True)
    #  if not args.samplesheet or args.root:
    #     print ("Error: Please provide either  samplesheet using -i/--samplesheet or s3 location using -r/--rooot option")
    #     sys.exit(1)


    if args.samples:
        '''
        

        '''

        samples = args.samples.split(",")
        if not args.input_dir:
            print("Error: --input_dir must be provided when --samples is specified. This should be the parent dir of the fatqs folder")
            sys.exit(1)
        out_dir = Path(args.input_dir).parent
        project_name = Path(args.input_dir).name
        print (f"Root directory: {out_dir}")
        print (f"Project ID: {project_name}")
        fastq_path = Path(args.input_dir) / "fastqs" 
        print (f"Looking for fastqs in: {fastq_path}")
        if not fastq_path.exists():
            print(f"Error: Fastq directory for sample '{args.samples}' not found at {fastq_path}")
            sys.exit(1)
        else:
            print(f"Using fastqs from: {fastq_path}")
            pattern1 = re.compile(r'(.+?)_S\d+_L\d+_R[12]_001\.fastq\.gz')
            pattern2 = re.compile(r'(?P<sample>.+?)_(?P<read>R[12])_001\.fastq\.gz')
            sample_ids = sorted({
                (pattern1.search(f.name) or pattern2.search(f.name)).group(1)
                for f in fastq_path.glob("*.fastq.gz")
                if pattern1.search(f.name) or pattern2.search(f.name)
            })
            
            if not sample_ids:
                print(f"Error: No samples found matching '{samples}' in {fastq_path}")
                sys.exit(1)
            else :
                download_status = True
                fastqs = list(fastq_path.rglob("*.fastq.gz")) 
                sample_ids = [sample_id for sample_id in sample_ids if any(sample_id.startswith(s) for s in samples)]


    elif args.root:

        print (f"Fetching FASTQs from S3 location: {args.root}")

        fastqs, download_status = s3_fetch_fastqs(args.root, out_dir, dry_run=args.dry_run)
        project_name =  args.root.split("/")[-2]
        print (f"Project ID: {project_name}")
        pattern1 = re.compile(r'(.+?)_S\d+_L\d+_R[12]_001\.fastq\.gz')
        pattern2 = re.compile(r'(?P<sample>.+?)_(?P<read>R[12])_001\.fastq\.gz')

        #match = pattern1.match(filename) or pattern2.match(filename)

        sample_ids = sorted({
            (pattern1.search(f.name) or pattern2.search(f.name)).group(1)
            for f in fastqs
            if pattern1.search(f.name) or pattern2.search(f.name)
        })

        #sample_ids = sorted({pattern.search(f.name).group(1) for f in fastqs if pattern.search(f.name)})



    elif args.samplesheet:

        '''
        Process samplesheet to get project names and sample IDs
        For each project:
            - Get project ID from BaseSpace
            - Download FASTQs
            - Map samples to FASTQs
            - Check for missing samples
            - Create samples.txt for STAR
            - Run STAR alignment pipeline
        '''
        samplesheeet_info = parse_samplesheet(args.samplesheet)

    
        project_names = set(row["ProjectName"] for row in samplesheeet_info.get("Cloud_Data", []))


        sample_ids = set(row["Sample_ID"] for row in samplesheeet_info.get("Cloud_Data", []))
        print (f"Attempting Demultiplex projects: {project_names}")
        for project_name in list(project_names):
            project = get_project_id(project_name)
            project_dir = out_dir /project_name
            project_dir.mkdir(parents=True, exist_ok=True)
           
            fastqs, download_status = download_project_fastqs(project['Id'], project_dir, sample_ids, dry_run=args.dry_run)
    else:
        print ("Error: Please provide either samplesheet using -i/--samplesheet or s3 location using -r/--root option")
        sys.exit(1)

    if not download_status:
        print ("No FASTQs found, exiting")
        sys.exit(1)
    else:

        ##Individual unique project folder will be cteated under out_dir
        fastq_dir = out_dir /project_name / "fastqs"
        out_dir = out_dir / project_name 
        print (fastq_dir)


    #         ##Create a samples.txt and slrum template for STAR
        
        samples_path = Path("samples.txt")
        samples_path.unlink(missing_ok=True)

        with samples_path.open("w") as f:
            f.write("Sample\tR1\tR2\n")
            for sample in sample_ids:
        # Find matching R1/R2 files from fastq_files
                r1 = next((f.as_posix() for f in fastqs if f.name.startswith(sample) and "_R1_" in f.name), None)
                r2 = next((f.as_posix() for f in fastqs if f.name.startswith(sample) and "_R2_" in f.name), None)
                if not (r1 and r2):
                    if args.dry_run:
                        r1 = f"DUMMY_R1_{sample}.fastq.gz"
                        r2 = f"DUMMY_R2_{sample}.fastq.gz"
                    else:
                        raise ValueError(f"Missing R1 or R2 for {sample}")
                f.write(f"{sample}\t{r1}\t{r2}\n")

        #TODO: DELETE/COMMENT this block  Later. This for testing only one sample

        # with samples_path.open("w") as f:
        #     # Take only the first sample
        #     sample = sample_ids[0]

        #     # Find first matching R1/R2 files from fastqs
        #     r1 = next((fq.as_posix() for fq in fastqs if fq.name.startswith(sample) and "_R1_" in fq.name), None)
        #     r2 = next((fq.as_posix() for fq in fastqs if fq.name.startswith(sample) and "_R2_" in fq.name), None)

        #     if not (r1 and r2):
        #         raise ValueError(f"Missing R1 or R2 for {sample}")

        #     # Write only the first sample
        #     f.write(f"{sample}\t{r1}\t{r2}\n")

           
        pipeline(
            "samples.txt", 
            sample_ids,
            fastq_dir,
            out_dir,
            genome_dir,
            config.LOCAL_GTF_FILE,
            threads,
            mem,
            time,
            Path("logs"),
            star_bin=config.LOCAL_STAR_BIN,
            dry_run=args.dry_run,
            slurm=args.slurm
        )


if __name__ == "__main__":
    main()

