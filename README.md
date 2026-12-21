# fungal_mtDNA

[![DOI](https://img.shields.io/badge/DOI-10.1038%2Fs41597--025--06447--x-blue.svg)](https://doi.org/10.1038/s41597-025-06447-x)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![Python 3.9+](https://img.shields.io/badge/Python-3.9%2B-blue.svg)](https://www.python.org/)
[![CI](https://github.com/msabrysarhan/fungal_mtDNA/actions/workflows/ci.yml/badge.svg)](https://github.com/msabrysarhan/fungal_mtDNA/actions/workflows/ci.yml)

A reproducible bioinformatics workflow for retrieving and assembling **fungal mitochondrial genomes (mitogenomes)** from public paired-end Illumina sequencing datasets (NCBI SRA / ENA) or local FASTQ files.

Because fungal mitochondrial DNA is present at high copy number relative to the nuclear genome in whole-genome sequencing (WGS) datasets, subsampling a modest number of read pairs after quality trimming is typically sufficient to assemble a complete circular mitogenome quickly with low memory usage, followed by organelle graph extraction with **GetOrganelle**.

---

## Workflow Overview

```mermaid
flowchart LR
    A["SRA/ENA Accession<br/>(--accession)"] -->|fastq-dl| C["Paired-End FASTQ"]
    B["Local Reads<br/>(--fastq1 / --fastq2)"] --> C
    C -->|fastp| D["Trimmed Reads &<br/>QC Reports"]
    D -->|"seqtk sample<br/>(default: 2M pairs)"| E["Subsampled Reads"]
    E -->|"SPAdes<br/>(--only-assembler)"| F["Assembly Graph<br/>(assembly_graph.fastg)"]
    F -->|"GetOrganelle<br/>(-F fungus_mt)"| G["Fungal Mitogenome<br/>(*.path_sequence.fasta &<br/>*.selected_graph.gfa)"]
```

| Step | Stage | Tool | Description |
| :--- | :--- | :--- | :--- |
| **1** | Tool Check | Built-in | Verifies required executables are on `PATH` and logs their paths & versions |
| **2** | Read Acquisition | `fastq-dl` *(if `--accession`)* | Downloads paired-end reads from ENA/SRA (or validates local FASTQ inputs) |
| **3** | Quality Trimming | `fastp` | Performs adapter trimming, quality filtering, and generates HTML/JSON QC reports |
| **4** | Read Subsampling | `seqtk` | Reproducibly subsamples paired reads (default: 2,000,000 pairs, seed `100`; optional) |
| **5** | *De Novo* Assembly | `spades.py` | Assembles reads with `--only-assembler` and outputs `assembly_graph.fastg` |
| **6** | Mitogenome Extraction | `get_organelle_from_assembly.py` | Extracts fungal mitochondrial genome paths from the assembly graph (`--run-getorganelle` or standalone) |

`assembly_workflow.py` uses **only the Python standard library** (no third-party Python packages are required to run the wrapper script itself).

---

## Installation

### 1. Clone the repository

```bash
git clone https://github.com/msabrysarhan/fungal_mtDNA.git
cd fungal_mtDNA
```

### 2. Create the Conda / Mamba environment (Recommended)

An [`environment.yml`](environment.yml) file is provided to install all required bioinformatics tools (`fastq-dl`, `fastp`, `seqtk`, `spades`, `getorganelle`, and `pigz`) from `conda-forge` and `bioconda`:

```bash
# Using mamba (recommended for faster solving)
mamba env create -f environment.yml
conda activate fungal_mtdna

# Or using conda
conda env create -f environment.yml
conda activate fungal_mtdna
```

> **Note:** If you only want to run `assembly_workflow.py` on local FASTQ files without GetOrganelle, only `fastp`, `seqtk`, and `spades.py` need to be installed on your `PATH`.

### 3. Initialize the GetOrganelle fungal mitochondrial database (Required for Step 6)

Before running GetOrganelle for the first time, download and initialize its `fungus_mt` reference database:

```bash
get_organelle_config.py --add fungus_mt
```

### 4. Verify your installation

```bash
python3 assembly_workflow.py --version
python3 assembly_workflow.py --accession SRR4063847 --output test_check --dry-run
```

---

## Usage

To view all command-line options:

```bash
python3 assembly_workflow.py -h
```

```text
usage: assembly_workflow.py [-h] [--accession ACCESSION] [--fastq1 FASTQ1]
                            [--fastq2 FASTQ2] [--sample_name SAMPLE_NAME]
                            --output OUTPUT [--threads THREADS] [--version]
                            [--sample-size SAMPLE_SIZE] [--seed SEED]
                            [--kmers KMERS] [--memory MEMORY]
                            [--run-getorganelle]
                            [--organelle-type ORGANELLE_TYPE]
                            [--skip-existing] [--force-download] [--dry-run]

A reproducible pipeline for downloading/processing paired-end Illumina reads
and performing de novo assembly (with optional GetOrganelle extraction) to
recover fungal mitochondrial genomes.

Input options (choose either --accession or --fastq1/--fastq2):
  --accession ACCESSION, -a ACCESSION
                        SRA/ENA run accession number (e.g., SRR4063847)
  --fastq1 FASTQ1, -f1 FASTQ1
                        Path to forward paired-end FASTQ file (R1)
  --fastq2 FASTQ2, -f2 FASTQ2
                        Path to reverse paired-end FASTQ file (R2)

General options:
  --sample_name SAMPLE_NAME, --sample-name SAMPLE_NAME, -n SAMPLE_NAME
                        Sample name prefix for outputs (defaults to accession
                        or 'sample')
  --output OUTPUT, -o OUTPUT
                        Output directory
  --threads THREADS, -t THREADS
                        Number of CPU threads to use (default: 1)
  --version, -v         show program's version number and exit

Pipeline tuning options:
  --sample-size SAMPLE_SIZE
                        Number of read pairs to subsample with seqtk; set to 0
                        to disable (default: 2000000)
  --seed SEED           Random seed for reproducible seqtk subsampling
                        (default: 100)
  --kmers KMERS         Comma-separated odd k-mer sizes for SPAdes (default:
                        21,33,55,77,89)
  --memory MEMORY, -m MEMORY
                        Memory limit in GB for SPAdes (optional; uses SPAdes
                        default if omitted)
  --run-getorganelle    Also run GetOrganelle (get_organelle_from_assembly.py)
                        on the SPAdes assembly graph
  --organelle-type ORGANELLE_TYPE, -F ORGANELLE_TYPE
                        Target organelle database for GetOrganelle (default:
                        fungus_mt)
  --skip-existing       Skip downstream steps whose non-empty output files
                        already exist
  --force-download      Re-download reads via fastq-dl even if non-empty FASTQ
                        files already exist
  --dry-run             Validate inputs and required tools, print the planned
                        workflow, and exit without running steps
```

---

### Example 1: Download and Assemble from an SRA/ENA Accession

```bash
python3 assembly_workflow.py \
  --accession SRR4063847 \
  --sample_name mlp_98AG31_v1 \
  --output output_directory \
  --threads 4
```

### Example 2: Assemble from Local Paired-End FASTQ Files

Input FASTQ files are read directly in place without making redundant copies.

```bash
python3 assembly_workflow.py \
  --fastq1 SRR4063847_1.fastq.gz \
  --fastq2 SRR4063847_2.fastq.gz \
  --sample_name mlp_98AG31_v1 \
  --output output_directory \
  --threads 4
```

### Example 3: Full End-to-End Run Including Mitogenome Extraction

Pass `--run-getorganelle` to automatically run `get_organelle_from_assembly.py` on the SPAdes assembly graph (`assembly_graph.fastg`) in one command:

```bash
python3 assembly_workflow.py \
  --accession SRR4063847 \
  --sample_name mlp_98AG31_v1 \
  --output output_directory \
  --threads 4 \
  --run-getorganelle
```

### Example 4: Running GetOrganelle Separately

If you ran `assembly_workflow.py` without `--run-getorganelle` (or want to tune GetOrganelle parameters manually), run [**GetOrganelle**](https://github.com/Kinggerm/GetOrganelle) directly on the SPAdes `assembly_graph.fastg`:

```bash
get_organelle_from_assembly.py \
  -g output_directory/spades_mlp_98AG31_v1/assembly_graph.fastg \
  -F fungus_mt \
  -o output_directory/getorganelle_mlp_98AG31_v1 \
  -t 4
```

### Example 5: Batch Processing Multiple SRA Accessions

Given a plain-text file `accessions.txt` containing one SRA/ENA run accession per line:

```bash
while read -r acc; do
  [ -z "$acc" ] && continue
  python3 assembly_workflow.py \
    --accession "$acc" \
    --output "results/${acc}" \
    --threads 8 \
    --run-getorganelle \
    --skip-existing
done < accessions.txt
```

---

## Output Directory Structure

After running the full workflow for sample `mlp_98AG31_v1` (from accession `SRR4063847`), the output directory will look like:

```text
output_directory/
├── SRR4063847_1.fastq.gz                     # Downloaded raw R1 reads (if --accession used)
├── SRR4063847_2.fastq.gz                     # Downloaded raw R2 reads (if --accession used)
├── mlp_98AG31_v1-run-info.tsv                # SRA/ENA run metadata recorded by fastq-dl
├── mlp_98AG31_v1_trimmed_1.fastq.gz          # Adapter-trimmed & filtered R1 reads
├── mlp_98AG31_v1_trimmed_2.fastq.gz          # Adapter-trimmed & filtered R2 reads
├── mlp_98AG31_v1_trimmed.html                # fastp HTML quality control report
├── mlp_98AG31_v1_trimmed.json                # fastp JSON quality control report
├── mlp_98AG31_v1_sampled_1.fastq.gz          # Subsampled R1 reads (omitted if --sample-size 0)
├── mlp_98AG31_v1_sampled_2.fastq.gz          # Subsampled R2 reads (omitted if --sample-size 0)
├── spades_mlp_98AG31_v1/
│   ├── assembly_graph.fastg                  # SPAdes assembly graph (input for GetOrganelle)
│   ├── assembly_graph_with_scaffolds.gfa     # GFA assembly graph (GFA 1.1 when SPAdes >= 4.0)
│   ├── contigs.fasta                         # Assembled contigs
│   └── scaffolds.fasta                       # Assembled scaffolds
├── getorganelle_mlp_98AG31_v1/               # Created when --run-getorganelle is enabled
│   ├── *.path_sequence.fasta                 # Recovered fungal mitochondrial genome sequence(s)
│   ├── *.selected_graph.gfa                  # Extracted mitogenome graph (inspect with Bandage)
│   └── get_org.log.txt                       # GetOrganelle detailed assembly log
└── log_mlp_98AG31_v1_YYYYMMDD_HHMMSS.txt     # Timestamped workflow log with tool versions & commands
```

> **Tip:** Load `*.selected_graph.gfa` (and the accompanying `*.csv` annotation table) into [**Bandage**](https://rrwick.github.io/Bandage/) to visually confirm circularity, repeat structure, and depth of coverage.

---

## Tuning & Troubleshooting

- **Short Illumina reads (< 90 bp):** SPAdes requires all k-mer sizes to be strictly smaller than the read length. For 75 bp reads, adjust `--kmers`, e.g., `--kmers 21,33,55`.
- **Fragmented mitogenome or low coverage:** Increase subsampling depth (e.g., `--sample-size 5000000`) or disable subsampling completely (`--sample-size 0`). Conversely, for extremely high-coverage libraries where nuclear noise complicates the graph, try reducing `--sample-size` (e.g., `1000000`).
- **SPAdes version compatibility (`--gfa11`):** `assembly_workflow.py` automatically detects whether the installed `spades.py` supports `--gfa11` (introduced in SPAdes 4.0) and omits it safely on SPAdes 3.x.
- **Resuming interrupted runs:** Re-run with `--skip-existing` to reuse already-completed non-empty intermediate outputs without starting from scratch.
- **Memory-constrained machines:** Pass `--memory 16` (in GB) to cap SPAdes RAM usage.
- **Single-end or multi-run accessions:** This workflow expects paired-end sequencing data from a single run accession (e.g., `SRR...`, `ERR...`, `DRR...`). If a BioSample/Experiment/BioProject accession contains multiple runs, pass a specific run accession or merge the paired FASTQ files manually and run with `--fastq1`/`--fastq2`.

---

## Running Tests

Unit tests use Python's built-in `unittest` module and do not require external bioinformatics tools or network access:

```bash
python3 -m unittest discover -s tests -v
```

---

## Citation

If you use this workflow in your research, please cite our published article (also available via [`CITATION.cff`](CITATION.cff) and GitHub's **"Cite this repository"** button):

> Sarhan, M.S., Abdalrahem, A., Maixner, F., & Fuchsberger, C. (2026). De novo assembly of complete circular mitochondrial genomes from 2,695 fungal species. *Scientific Data*, 13, 28. https://doi.org/10.1038/s41597-025-06447-x

```bibtex
@article{Sarhan2026,
  author  = {Sarhan, Mohamed S. and Abdalrahem, Ammar and Maixner, Frank and Fuchsberger, Christian},
  title   = {De novo assembly of complete circular mitochondrial genomes from 2,695 fungal species},
  journal = {Scientific Data},
  year    = {2026},
  volume  = {13},
  pages   = {28},
  doi     = {10.1038/s41597-025-06447-x},
  url     = {https://doi.org/10.1038/s41597-025-06447-x}
}
```

Please also cite the underlying bioinformatics tools used by this pipeline:

- **fastq-dl**: Petit III RA, Read TD. [github.com/rpetit3/fastq-dl](https://github.com/rpetit3/fastq-dl)
- **fastp**: Chen S, Zhou Y, Chen Y, Gu J (2018). *fastp: an ultra-fast all-in-one FASTQ preprocessor*. Bioinformatics, 34(17): i884–i890.
- **seqtk**: Li H. [github.com/lh3/seqtk](https://github.com/lh3/seqtk)
- **SPAdes**: Prjibelski A, Antipov D, Meleshko D, Lapidus A, Korobeynikov A (2020). *Using SPAdes de novo assembler*. Current Protocols in Bioinformatics, 70(1): e102.
- **GetOrganelle**: Jin JJ, Yu WB, Yang JB, Song Y, dePamphilis CW, Yi TS, Li DZ (2020). *GetOrganelle: a fast and versatile toolkit for accurate de novo assembly of organelle genomes*. Genome Biology, 21: 241.

---

## License

This project is licensed under the MIT License — see the [LICENSE](LICENSE) file for details.
