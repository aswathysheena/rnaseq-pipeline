import os
from pathlib import Path

# --- S3 URIs (Update these with your actual S3 paths) ---
# Default to 'bulk-rnaseq-app-storage' if environment variable is not set
S3_ROOT = os.getenv("S3_BUCKET_NAME", "your-s3-bucket-name")
S3_STAR_DIR = f"s3://{S3_ROOT}/pipeline/dependency/STAR/"
S3_CELL_RANGER_BINARY = f"s3://{S3_ROOT}/pipeline/dependency/cellranger-9.0.1.tar.gz"
S3_GENOME_DIR = f"s3://{S3_ROOT}/pipeline/reference/HUMAN_VIRAL_GENOME/"
S3_GTF_FILE = f"s3://{S3_ROOT}/pipeline/reference/GRCh38_VIRAL.gtf"

# --- Local Paths ---
# Default to a 'deps' directory within the project root
PROJECT_ROOT = Path(__file__).parent.parent
DEPS_DIR = PROJECT_ROOT / "deps"
BIN_DIR = DEPS_DIR / "bin"
REF_DIR = DEPS_DIR / "references"

# Specific Local Paths (resolved at runtime)
LOCAL_STAR_BIN = BIN_DIR / "STAR" / "bin" / "Linux_x86_64_static" / "STAR"
LOCAL_CELL_RANGER_BIN = BIN_DIR / "cellranger"
LOCAL_GENOME_DIR = REF_DIR / "HUMAN_VIRAL_GENOME"
LOCAL_GTF_FILE = REF_DIR / "GRCh38_VIRAL.gtf"

# Ensure directories exist
DEPS_DIR.mkdir(parents=True, exist_ok=True)
BIN_DIR.mkdir(parents=True, exist_ok=True)
REF_DIR.mkdir(parents=True, exist_ok=True)
