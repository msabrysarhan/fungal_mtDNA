#!/usr/bin/env python3
"""Pipeline for assembling fungal mitochondrial genomes from public SRA/ENA or local FASTQ data.

Workflow steps:
    1. Tool check & version logging
    2. Download paired-end reads via fastq-dl (or validate local paired-end FASTQ files)
    3. Adapter trimming and quality filtering via fastp
    4. Reproducible read subsampling via seqtk (optional, enabled by default)
    5. De novo assembly via SPAdes
    6. Optional mitochondrial genome extraction via GetOrganelle (--run-getorganelle)
"""

from __future__ import annotations

import argparse
import csv
import gzip
import logging
import os
import re
import shlex
import shutil
import subprocess
import sys
import time
from datetime import datetime
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

__version__ = "1.1.0"

DEFAULT_SAMPLE_SIZE = 2_000_000
DEFAULT_SEED = 100
DEFAULT_KMERS = "21,33,55,77,89"
DEFAULT_ORGANELLE_TYPE = "fungus_mt"


def is_nonempty_file(path: Path) -> bool:
    """Return True if path exists, is a regular file, and has size > 0 bytes."""
    return path.is_file() and path.stat().st_size > 0


def format_cmd(cmd: Sequence[str]) -> str:
    """Format a command list safely for human-readable logging."""
    return shlex.join(cmd)


def setup_logger(log_file: Path) -> logging.Logger:
    """Configure a logger that writes timestamped messages to stdout and log_file."""
    logger = logging.getLogger("fungal_mtdna")
    logger.setLevel(logging.INFO)
    logger.propagate = False

    # Close and clear any pre-existing handlers (important across repeated invocations/tests).
    for handler in list(logger.handlers):
        handler.close()
        logger.removeHandler(handler)

    formatter = logging.Formatter("[%(asctime)s] %(levelname)s: %(message)s", datefmt="%Y-%m-%d %H:%M:%S")

    console_handler = logging.StreamHandler(sys.stdout)
    console_handler.setFormatter(formatter)
    logger.addHandler(console_handler)

    file_handler = logging.FileHandler(log_file, mode="a", encoding="utf-8")
    file_handler.setFormatter(formatter)
    logger.addHandler(file_handler)

    return logger


def get_tool_version(tool_name: str) -> str:
    """Best-effort version string lookup for reproducibility logging."""
    version_commands: Dict[str, List[str]] = {
        "fastq-dl": ["fastq-dl", "--version"],
        "fastp": ["fastp", "--version"],
        "seqtk": ["seqtk"],
        "spades.py": ["spades.py", "--version"],
        "get_organelle_from_assembly.py": ["get_organelle_from_assembly.py", "--version"],
        "pigz": ["pigz", "--version"],
        "gzip": ["gzip", "--version"],
    }
    cmd = version_commands.get(tool_name, [tool_name, "--version"])
    try:
        proc = subprocess.run(
            cmd,
            capture_output=True,
            text=True,
            timeout=15,
            check=False,
        )
        combined = f"{proc.stdout}\n{proc.stderr}"
        for line in combined.splitlines():
            stripped = line.strip()
            if not stripped:
                continue
            if tool_name == "seqtk":
                if stripped.lower().startswith("version:"):
                    return stripped
                continue
            return stripped
    except (OSError, subprocess.SubprocessError):
        pass
    return "unknown"


def check_tool(tool_name: str, logger: logging.Logger) -> str:
    """Verify that an external executable is on PATH and log its path and version."""
    tool_path = shutil.which(tool_name)
    if tool_path is None:
        logger.error("Step 1: Tool check failed — '%s' was not found on PATH or is not executable.", tool_name)
        raise FileNotFoundError(f"Required tool not found on PATH: {tool_name}")

    version = get_tool_version(tool_name)
    logger.info("Step 1: Tool check OK — %s (%s) at %s", tool_name, version, tool_path)
    return tool_path


def spades_supports_gfa11() -> bool:
    """Return True if the installed SPAdes executable supports the --gfa11 flag (SPAdes >= 4.0)."""
    try:
        help_proc = subprocess.run(
            ["spades.py", "--help"],
            capture_output=True,
            text=True,
            timeout=15,
            check=False,
        )
        if "--gfa11" in f"{help_proc.stdout}\n{help_proc.stderr}":
            return True

        ver_proc = subprocess.run(
            ["spades.py", "--version"],
            capture_output=True,
            text=True,
            timeout=15,
            check=False,
        )
        match = re.search(r"v?(\d+)\.(\d+)", f"{ver_proc.stdout}\n{ver_proc.stderr}")
        if match and int(match.group(1)) >= 4:
            return True
    except (OSError, subprocess.SubprocessError):
        pass
    return False


def run_external_command(
    cmd: Sequence[str],
    log_file: Path,
    logger: logging.Logger,
    step_label: str,
) -> None:
    """Run an external command without a shell, appending its output to log_file."""
    logger.info("%s: Running command: %s", step_label, format_cmd(cmd))
    start = time.monotonic()

    with open(log_file, "a", encoding="utf-8") as log_handle:
        log_handle.write(f"\n--- {step_label} output ({format_cmd(cmd)}) ---\n")
        log_handle.flush()
        try:
            subprocess.run(
                list(cmd),
                check=True,
                stdout=log_handle,
                stderr=subprocess.STDOUT,
            )
        except subprocess.CalledProcessError as exc:
            elapsed = time.monotonic() - start
            logger.error(
                "%s: Failed with exit code %d after %.1fs. See details in %s",
                step_label,
                exc.returncode,
                elapsed,
                log_file,
            )
            raise RuntimeError(f"{step_label} failed with exit code {exc.returncode}") from exc
        except OSError as exc:
            logger.error("%s: Could not execute command (%s).", step_label, exc)
            raise RuntimeError(f"{step_label} could not execute: {exc}") from exc

    elapsed = time.monotonic() - start
    logger.info("%s: Completed successfully in %.1fs.", step_label, elapsed)


def find_downloaded_fastqs(
    accession: str,
    sample_name: str,
    output_dir: Path,
) -> Tuple[Optional[Path], Optional[Path]]:
    """Locate paired-end FASTQ files produced by fastq-dl.

    fastq-dl names FASTQ files using the SRA/ENA run accession (e.g., SRR4063847_1.fastq.gz),
    while --prefix only names the metadata files (e.g., <sample_name>-run-info.tsv).
    """
    # 1. Standard fastq-dl output naming for run accessions (<accession>_1/2.fastq.gz)
    acc_r1 = output_dir / f"{accession}_1.fastq.gz"
    acc_r2 = output_dir / f"{accession}_2.fastq.gz"
    if is_nonempty_file(acc_r1) and is_nonempty_file(acc_r2):
        return acc_r1, acc_r2

    # 2. Backward-compatible check if user already placed <sample_name>_1/2.fastq.gz
    sample_r1 = output_dir / f"{sample_name}_1.fastq.gz"
    sample_r2 = output_dir / f"{sample_name}_2.fastq.gz"
    if is_nonempty_file(sample_r1) and is_nonempty_file(sample_r2):
        return sample_r1, sample_r2

    # 3. Inspect fastq-dl metadata table (<sample_name>-run-info.tsv) for non-run accessions
    run_info_file = output_dir / f"{sample_name}-run-info.tsv"
    if is_nonempty_file(run_info_file):
        run_accessions: List[str] = []
        with open(run_info_file, "r", encoding="utf-8", newline="") as handle:
            reader = csv.DictReader(handle, delimiter="\t")
            for row in reader:
                run_acc = (row.get("run_accession") or "").strip()
                if run_acc and run_acc not in run_accessions:
                    run_accessions.append(run_acc)

        if len(run_accessions) == 1:
            run_acc = run_accessions[0]
            run_r1 = output_dir / f"{run_acc}_1.fastq.gz"
            run_r2 = output_dir / f"{run_acc}_2.fastq.gz"
            if is_nonempty_file(run_r1) and is_nonempty_file(run_r2):
                return run_r1, run_r2
            single_end = output_dir / f"{run_acc}.fastq.gz"
            if is_nonempty_file(single_end):
                raise RuntimeError(
                    f"Accession {accession} (run {run_acc}) downloaded single-end reads ({single_end.name}). "
                    "This pipeline requires paired-end reads."
                )
        elif len(run_accessions) > 1:
            runs_preview = ", ".join(run_accessions[:5])
            suffix = "..." if len(run_accessions) > 5 else ""
            raise RuntimeError(
                f"Accession {accession} maps to {len(run_accessions)} runs ({runs_preview}{suffix}). "
                "Please specify a single SRA/ENA Run accession (e.g., SRR/ERR/DRR...) or merge the FASTQ files "
                "and supply them via --fastq1 and --fastq2."
            )

    # 4. Detect single-end file directly
    for candidate in (output_dir / f"{accession}.fastq.gz", output_dir / f"{sample_name}.fastq.gz"):
        if is_nonempty_file(candidate):
            raise RuntimeError(
                f"Accession {accession} produced single-end reads ({candidate.name}). "
                "This pipeline requires paired-end reads."
            )

    return None, None


def download_reads(
    accession: str,
    output_dir: Path,
    sample_name: str,
    threads: int,
    log_file: Path,
    logger: logging.Logger,
    force_download: bool = False,
) -> Tuple[Path, Path]:
    """Download paired-end reads for an SRA/ENA accession using fastq-dl."""
    if not force_download:
        existing_r1, existing_r2 = find_downloaded_fastqs(accession, sample_name, output_dir)
        if existing_r1 and existing_r2:
            logger.info(
                "Step 2: Non-empty FASTQ files for accession %s already exist (%s, %s). Skipping download.",
                accession,
                existing_r1.name,
                existing_r2.name,
            )
            return existing_r1, existing_r2

    cmd = [
        "fastq-dl",
        "-a",
        accession,
        "--prefix",
        sample_name,
        "--outdir",
        str(output_dir),
        "--cpus",
        str(threads),
        "--force",
    ]
    run_external_command(cmd, log_file, logger, f"Step 2: Downloading reads ({accession})")

    fastq1, fastq2 = find_downloaded_fastqs(accession, sample_name, output_dir)
    if not fastq1 or not fastq2:
        raise RuntimeError(
            f"fastq-dl finished for accession {accession}, but expected paired-end FASTQ files "
            f"({accession}_1.fastq.gz and {accession}_2.fastq.gz) were not found or were empty in {output_dir}. "
            f"Check {log_file} for details."
        )

    logger.info("Step 2: Located downloaded FASTQ files: %s, %s", fastq1, fastq2)
    return fastq1, fastq2


def validate_local_fastqs(fastq1: Path, fastq2: Path, logger: logging.Logger) -> Tuple[Path, Path]:
    """Validate that local paired-end FASTQ files exist, are non-empty, and are distinct."""
    for label, path in (("--fastq1", fastq1), ("--fastq2", fastq2)):
        if not path.exists():
            raise FileNotFoundError(f"{label} does not exist: {path}")
        if not path.is_file():
            raise ValueError(f"{label} is not a regular file: {path}")
        if path.stat().st_size == 0:
            raise ValueError(f"{label} is empty (0 bytes): {path}")

    if os.path.samefile(fastq1, fastq2):
        raise ValueError(f"--fastq1 and --fastq2 point to the same file: {fastq1}")

    resolved1 = fastq1.resolve()
    resolved2 = fastq2.resolve()
    logger.info("Step 2: Using local paired-end FASTQ files: %s, %s", resolved1, resolved2)
    return resolved1, resolved2


def run_fastp(
    fastq1: Path,
    fastq2: Path,
    sample_name: str,
    threads: int,
    output_dir: Path,
    log_file: Path,
    logger: logging.Logger,
    skip_existing: bool = False,
) -> Tuple[Path, Path, Path, Path]:
    """Trim adapters and filter low-quality reads with fastp."""
    trimmed_fastq1 = output_dir / f"{sample_name}_trimmed_1.fastq.gz"
    trimmed_fastq2 = output_dir / f"{sample_name}_trimmed_2.fastq.gz"
    qc_json = output_dir / f"{sample_name}_trimmed.json"
    qc_html = output_dir / f"{sample_name}_trimmed.html"

    if skip_existing and is_nonempty_file(trimmed_fastq1) and is_nonempty_file(trimmed_fastq2):
        logger.info("Step 3: Trimmed FASTQ files already exist. Skipping fastp.")
        return trimmed_fastq1, trimmed_fastq2, qc_json, qc_html

    cmd = [
        "fastp",
        "--in1",
        str(fastq1),
        "--in2",
        str(fastq2),
        "--out1",
        str(trimmed_fastq1),
        "--out2",
        str(trimmed_fastq2),
        "--thread",
        str(threads),
        "-j",
        str(qc_json),
        "-h",
        str(qc_html),
    ]
    run_external_command(cmd, log_file, logger, "Step 3: Running fastp")

    if not (is_nonempty_file(trimmed_fastq1) and is_nonempty_file(trimmed_fastq2)):
        raise RuntimeError(
            f"fastp completed but produced missing or empty trimmed FASTQ files in {output_dir}."
        )

    return trimmed_fastq1, trimmed_fastq2, qc_json, qc_html


def _subsample_single_fastq(
    input_fastq: Path,
    output_fastq: Path,
    sample_size: int,
    seed: int,
    threads: int,
    log_file: Path,
    logger: logging.Logger,
) -> None:
    """Subsample a single FASTQ file with seqtk and gzip-compress safely without shell=True."""
    seqtk_cmd = ["seqtk", "sample", f"-s{seed}", str(input_fastq), str(sample_size)]
    tmp_output = output_fastq.with_name(f"{output_fastq.name}.tmp")

    pigz_path = shutil.which("pigz")
    gzip_path = shutil.which("gzip")

    if pigz_path:
        compressor_cmd: Optional[List[str]] = ["pigz", "-c", "-p", str(threads)]
    elif gzip_path:
        compressor_cmd = ["gzip", "-c"]
    else:
        compressor_cmd = None

    compressor_desc = format_cmd(compressor_cmd) if compressor_cmd else "python gzip"
    logger.info(
        "Step 4: Subsampling %s -> %s (%s | %s)",
        input_fastq.name,
        output_fastq.name,
        format_cmd(seqtk_cmd),
        compressor_desc,
    )

    try:
        with open(log_file, "a", encoding="utf-8") as log_handle:
            log_handle.write(f"\n--- Step 4: seqtk ({input_fastq.name}) ---\n")
            log_handle.flush()

            if compressor_cmd is not None:
                with open(tmp_output, "wb") as out_handle:
                    seqtk_proc = subprocess.Popen(
                        seqtk_cmd,
                        stdout=subprocess.PIPE,
                        stderr=log_handle,
                    )
                    assert seqtk_proc.stdout is not None
                    comp_proc = subprocess.Popen(
                        compressor_cmd,
                        stdin=seqtk_proc.stdout,
                        stdout=out_handle,
                        stderr=log_handle,
                    )
                    # Allow seqtk to receive SIGPIPE if the compressor terminates early.
                    seqtk_proc.stdout.close()

                    comp_rc = comp_proc.wait()
                    seqtk_rc = seqtk_proc.wait()

                if seqtk_rc != 0:
                    raise RuntimeError(
                        f"seqtk failed on {input_fastq} with exit code {seqtk_rc}. See {log_file}."
                    )
                if comp_rc != 0:
                    raise RuntimeError(
                        f"Compression ({compressor_cmd[0]}) failed for {output_fastq} with exit code {comp_rc}. "
                        f"See {log_file}."
                    )
            else:
                seqtk_proc = subprocess.Popen(
                    seqtk_cmd,
                    stdout=subprocess.PIPE,
                    stderr=log_handle,
                )
                assert seqtk_proc.stdout is not None
                with gzip.open(tmp_output, "wb") as gz_out:
                    shutil.copyfileobj(seqtk_proc.stdout, gz_out)
                seqtk_proc.stdout.close()
                seqtk_rc = seqtk_proc.wait()
                if seqtk_rc != 0:
                    raise RuntimeError(
                        f"seqtk failed on {input_fastq} with exit code {seqtk_rc}. See {log_file}."
                    )

        if not is_nonempty_file(tmp_output):
            raise RuntimeError(f"Subsampled FASTQ output is empty: {output_fastq}")

        tmp_output.replace(output_fastq)
    except Exception:
        if tmp_output.exists():
            tmp_output.unlink()
        raise


def sample_reads(
    fastq1: Path,
    fastq2: Path,
    sample_name: str,
    output_dir: Path,
    log_file: Path,
    logger: logging.Logger,
    sample_size: int = DEFAULT_SAMPLE_SIZE,
    seed: int = DEFAULT_SEED,
    threads: int = 1,
    skip_existing: bool = False,
) -> Tuple[Path, Path]:
    """Subsample paired-end reads reproducibly with seqtk using the same seed for both mates."""
    if sample_size == 0:
        logger.info("Step 4: Read subsampling disabled (--sample-size 0). Using trimmed reads directly.")
        return fastq1, fastq2

    sampled_fastq1 = output_dir / f"{sample_name}_sampled_1.fastq.gz"
    sampled_fastq2 = output_dir / f"{sample_name}_sampled_2.fastq.gz"

    if skip_existing and is_nonempty_file(sampled_fastq1) and is_nonempty_file(sampled_fastq2):
        logger.info("Step 4: Sampled FASTQ files already exist. Skipping seqtk subsampling.")
        return sampled_fastq1, sampled_fastq2

    start = time.monotonic()
    logger.info("Step 4: Sampling up to %d read pairs with seed %d...", sample_size, seed)
    _subsample_single_fastq(fastq1, sampled_fastq1, sample_size, seed, threads, log_file, logger)
    _subsample_single_fastq(fastq2, sampled_fastq2, sample_size, seed, threads, log_file, logger)
    elapsed = time.monotonic() - start
    logger.info("Step 4: Read subsampling completed successfully in %.1fs.", elapsed)

    return sampled_fastq1, sampled_fastq2


def run_spades(
    sampled_fastq1: Path,
    sampled_fastq2: Path,
    sample_name: str,
    output_dir: Path,
    threads: int,
    log_file: Path,
    logger: logging.Logger,
    kmers: str = DEFAULT_KMERS,
    memory: Optional[int] = None,
    skip_existing: bool = False,
) -> Path:
    """Assemble reads de novo using SPAdes."""
    spades_output_dir = output_dir / f"spades_{sample_name}"
    assembly_graph = spades_output_dir / "assembly_graph.fastg"

    if skip_existing and is_nonempty_file(assembly_graph):
        logger.info("Step 5: SPAdes assembly graph already exists (%s). Skipping SPAdes.", assembly_graph)
        return spades_output_dir

    cmd = [
        "spades.py",
        "--only-assembler",
        "-1",
        str(sampled_fastq1),
        "-2",
        str(sampled_fastq2),
        "-o",
        str(spades_output_dir),
        "-t",
        str(threads),
        "-k",
        kmers,
    ]
    if memory is not None:
        cmd.extend(["-m", str(memory)])

    if spades_supports_gfa11():
        cmd.append("--gfa11")
    else:
        logger.info("Step 5: Installed SPAdes does not require/support --gfa11; omitting flag.")

    run_external_command(cmd, log_file, logger, "Step 5: Running SPAdes assembler")

    if not is_nonempty_file(assembly_graph):
        logger.warning(
            "Step 5: SPAdes finished, but %s was not found or is empty.",
            assembly_graph,
        )

    return spades_output_dir


def run_getorganelle(
    spades_output_dir: Path,
    sample_name: str,
    output_dir: Path,
    threads: int,
    log_file: Path,
    logger: logging.Logger,
    organelle_type: str = DEFAULT_ORGANELLE_TYPE,
    skip_existing: bool = False,
) -> Path:
    """Extract mitochondrial genome sequences from the SPAdes assembly graph using GetOrganelle."""
    assembly_graph = spades_output_dir / "assembly_graph.fastg"
    if not is_nonempty_file(assembly_graph):
        raise FileNotFoundError(
            f"SPAdes assembly graph not found or empty: {assembly_graph}. Cannot run GetOrganelle."
        )

    getorg_output_dir = output_dir / f"getorganelle_{sample_name}"
    existing_fastas = sorted(
        p for p in getorg_output_dir.glob("*.path_sequence.fasta") if is_nonempty_file(p)
    ) if getorg_output_dir.is_dir() else []

    if skip_existing and existing_fastas:
        logger.info(
            "Step 6: GetOrganelle output already exists in %s (%d FASTA path file(s)). Skipping GetOrganelle.",
            getorg_output_dir,
            len(existing_fastas),
        )
        return getorg_output_dir

    cmd = [
        "get_organelle_from_assembly.py",
        "-g",
        str(assembly_graph),
        "-F",
        organelle_type,
        "-o",
        str(getorg_output_dir),
        "-t",
        str(threads),
        "--overwrite",
    ]
    run_external_command(cmd, log_file, logger, "Step 6: Running GetOrganelle")

    extracted_fastas = sorted(
        p for p in getorg_output_dir.glob("*.path_sequence.fasta") if is_nonempty_file(p)
    )
    if extracted_fastas:
        logger.info(
            "Step 6: Recovered %d organelle path sequence file(s): %s",
            len(extracted_fastas),
            ", ".join(p.name for p in extracted_fastas),
        )
    else:
        logger.warning(
            "Step 6: GetOrganelle finished, but no *.path_sequence.fasta files were found in %s. "
            "Check %s and %s/get_org.log.txt for details.",
            getorg_output_dir,
            log_file,
            getorg_output_dir,
        )

    return getorg_output_dir


def validate_kmers(kmers: str) -> str:
    """Validate comma-separated SPAdes k-mer sizes (positive odd integers <= 127)."""
    parts = [part.strip() for part in kmers.split(",") if part.strip()]
    if not parts:
        raise ValueError("k-mer list cannot be empty.")

    parsed: List[int] = []
    for part in parts:
        if not part.isdigit():
            raise ValueError(f"Invalid k-mer size '{part}': must be a positive odd integer.")
        val = int(part)
        if val < 1 or val > 127 or val % 2 == 0:
            raise ValueError(f"Invalid k-mer size '{val}': SPAdes requires odd integers between 1 and 127.")
        parsed.append(val)

    if len(set(parsed)) != len(parsed):
        raise ValueError(f"Duplicate k-mer sizes are not allowed: {kmers}")
    if parsed != sorted(parsed):
        raise ValueError(f"k-mer sizes must be in ascending order: {kmers}")

    return ",".join(str(k) for k in parsed)


def validate_identifier(value: str, label: str) -> str:
    """Ensure sample names and accessions are safe single path components."""
    cleaned = value.strip()
    if not cleaned:
        raise ValueError(f"{label} cannot be empty.")
    if cleaned in {".", ".."} or "/" in cleaned or "\\" in cleaned:
        raise ValueError(f"{label} must not contain path separators or relative path segments: '{value}'")
    if any(ch.isspace() for ch in cleaned):
        raise ValueError(f"{label} must not contain whitespace: '{value}'")
    return cleaned


def build_parser() -> argparse.ArgumentParser:
    """Construct the command-line argument parser."""
    parser = argparse.ArgumentParser(
        prog="assembly_workflow.py",
        description=(
            "A reproducible pipeline for downloading/processing paired-end Illumina reads and "
            "performing de novo assembly (with optional GetOrganelle extraction) to recover "
            "fungal mitochondrial genomes."
        ),
    )

    input_group = parser.add_argument_group("Input options (choose either --accession or --fastq1/--fastq2)")
    input_group.add_argument("--accession", "-a", help="SRA/ENA run accession number (e.g., SRR4063847)")
    input_group.add_argument("--fastq1", "-f1", help="Path to forward paired-end FASTQ file (R1)")
    input_group.add_argument("--fastq2", "-f2", help="Path to reverse paired-end FASTQ file (R2)")

    general_group = parser.add_argument_group("General options")
    general_group.add_argument(
        "--sample_name",
        "--sample-name",
        "-n",
        dest="sample_name",
        help="Sample name prefix for outputs (defaults to accession or 'sample')",
    )
    general_group.add_argument("--output", "-o", required=True, help="Output directory")
    general_group.add_argument(
        "--threads",
        "-t",
        type=int,
        default=1,
        help="Number of CPU threads to use (default: 1)",
    )
    general_group.add_argument(
        "--version",
        "-v",
        action="version",
        version=f"%(prog)s {__version__}",
    )

    pipeline_group = parser.add_argument_group("Pipeline tuning options")
    pipeline_group.add_argument(
        "--sample-size",
        type=int,
        default=DEFAULT_SAMPLE_SIZE,
        help=f"Number of read pairs to subsample with seqtk; set to 0 to disable (default: {DEFAULT_SAMPLE_SIZE})",
    )
    pipeline_group.add_argument(
        "--seed",
        type=int,
        default=DEFAULT_SEED,
        help=f"Random seed for reproducible seqtk subsampling (default: {DEFAULT_SEED})",
    )
    pipeline_group.add_argument(
        "--kmers",
        default=DEFAULT_KMERS,
        help=f"Comma-separated odd k-mer sizes for SPAdes (default: {DEFAULT_KMERS})",
    )
    pipeline_group.add_argument(
        "--memory",
        "-m",
        type=int,
        default=None,
        help="Memory limit in GB for SPAdes (optional; uses SPAdes default if omitted)",
    )
    pipeline_group.add_argument(
        "--run-getorganelle",
        action="store_true",
        help="Also run GetOrganelle (get_organelle_from_assembly.py) on the SPAdes assembly graph",
    )
    pipeline_group.add_argument(
        "--organelle-type",
        "-F",
        default=DEFAULT_ORGANELLE_TYPE,
        help=f"Target organelle database for GetOrganelle (default: {DEFAULT_ORGANELLE_TYPE})",
    )
    pipeline_group.add_argument(
        "--skip-existing",
        action="store_true",
        help="Skip downstream steps whose non-empty output files already exist",
    )
    pipeline_group.add_argument(
        "--force-download",
        action="store_true",
        help="Re-download reads via fastq-dl even if non-empty FASTQ files already exist",
    )
    pipeline_group.add_argument(
        "--dry-run",
        action="store_true",
        help="Validate inputs and required tools, print the planned workflow, and exit without running steps",
    )

    return parser


def parse_and_validate_args(argv: Optional[Sequence[str]] = None) -> argparse.Namespace:
    """Parse and validate CLI arguments, failing fast before creating outputs."""
    parser = build_parser()
    args = parser.parse_args(argv)

    # Validate input combinations
    if bool(args.fastq1) != bool(args.fastq2):
        parser.error("Both --fastq1 and --fastq2 must be provided together.")

    if args.accession and (args.fastq1 or args.fastq2):
        parser.error("Cannot provide both --accession and --fastq1/--fastq2. Choose one input method.")

    if not args.accession and not (args.fastq1 and args.fastq2):
        parser.error("Either --accession or both --fastq1 and --fastq2 must be provided.")

    if args.threads < 1:
        parser.error("--threads must be a positive integer (>= 1).")

    if args.sample_size < 0:
        parser.error("--sample-size must be >= 0 (use 0 to disable subsampling).")

    if args.memory is not None and args.memory < 1:
        parser.error("--memory must be a positive integer in GB (>= 1).")

    try:
        args.kmers = validate_kmers(args.kmers)
    except ValueError as exc:
        parser.error(str(exc))

    try:
        if args.accession:
            args.accession = validate_identifier(args.accession, "--accession")
        if args.sample_name:
            args.sample_name = validate_identifier(args.sample_name, "--sample_name")
        if args.organelle_type:
            args.organelle_type = validate_identifier(args.organelle_type, "--organelle-type")
    except ValueError as exc:
        parser.error(str(exc))

    if not args.sample_name:
        args.sample_name = args.accession if args.accession else "sample"

    return args


def required_tools_for_args(args: argparse.Namespace) -> List[str]:
    """Return the exact list of external CLI tools required for the chosen options."""
    tools: List[str] = []
    if args.accession:
        tools.append("fastq-dl")
    tools.append("fastp")
    if args.sample_size > 0:
        tools.append("seqtk")
    tools.append("spades.py")
    if args.run_getorganelle:
        tools.append("get_organelle_from_assembly.py")
    return tools


def main(argv: Optional[Sequence[str]] = None) -> int:
    """Entry point for the fungal mitochondrial genome assembly workflow."""
    args = parse_and_validate_args(argv)
    output_dir = Path(args.output)
    sample_name = args.sample_name

    # Validate local FASTQ files before creating output directories if running in local mode.
    if args.fastq1 and args.fastq2:
        fastq1_input = Path(args.fastq1)
        fastq2_input = Path(args.fastq2)
        for label, path in (("--fastq1", fastq1_input), ("--fastq2", fastq2_input)):
            if not path.is_file() or path.stat().st_size == 0:
                print(f"Error: {label} must be an existing non-empty file: {path}", file=sys.stderr)
                return 1
        if os.path.samefile(fastq1_input, fastq2_input):
            print(f"Error: --fastq1 and --fastq2 point to the same file: {fastq1_input}", file=sys.stderr)
            return 1

    output_dir.mkdir(parents=True, exist_ok=True)
    log_file = output_dir / f"log_{sample_name}_{datetime.now().strftime('%Y%m%d_%H%M%S')}.txt"
    logger = setup_logger(log_file)

    try:
        logger.info("Starting fungal_mtDNA assembly workflow v%s", __version__)
        logger.info("Sample name: %s | Output directory: %s | Threads: %d", sample_name, output_dir, args.threads)
        logger.info(
            "Parameters: sample_size=%d, seed=%d, kmers=%s, memory=%s, run_getorganelle=%s, skip_existing=%s",
            args.sample_size,
            args.seed,
            args.kmers,
            args.memory if args.memory is not None else "default",
            args.run_getorganelle,
            args.skip_existing,
        )

        # Step 1: Check required external tools
        for tool in required_tools_for_args(args):
            check_tool(tool, logger)

        if args.dry_run:
            logger.info("Dry run enabled — inputs and tools validated successfully. Planned steps:")
            if args.accession:
                logger.info("  Step 2: Download reads for %s via fastq-dl into %s", args.accession, output_dir)
            else:
                logger.info("  Step 2: Use local FASTQ files: %s, %s", args.fastq1, args.fastq2)
            logger.info("  Step 3: Trim and QC reads with fastp")
            if args.sample_size > 0:
                logger.info("  Step 4: Subsample %d read pairs with seqtk (seed %d)", args.sample_size, args.seed)
            else:
                logger.info("  Step 4: Skip subsampling (--sample-size 0)")
            logger.info("  Step 5: Assemble reads with SPAdes (-k %s)", args.kmers)
            if args.run_getorganelle:
                logger.info("  Step 6: Extract organelle genome with GetOrganelle (-F %s)", args.organelle_type)
            logger.info("Dry run complete. Log saved to %s", log_file)
            return 0

        # Step 2: Acquire or validate paired-end reads
        if args.accession:
            fastq1, fastq2 = download_reads(
                accession=args.accession,
                output_dir=output_dir,
                sample_name=sample_name,
                threads=args.threads,
                log_file=log_file,
                logger=logger,
                force_download=args.force_download,
            )
        else:
            fastq1, fastq2 = validate_local_fastqs(Path(args.fastq1), Path(args.fastq2), logger)

        # Step 3: Adapter trimming and QC with fastp
        trimmed_fastq1, trimmed_fastq2, qc_json, qc_html = run_fastp(
            fastq1=fastq1,
            fastq2=fastq2,
            sample_name=sample_name,
            threads=args.threads,
            output_dir=output_dir,
            log_file=log_file,
            logger=logger,
            skip_existing=args.skip_existing,
        )

        # Step 4: Read subsampling with seqtk
        sampled_fastq1, sampled_fastq2 = sample_reads(
            fastq1=trimmed_fastq1,
            fastq2=trimmed_fastq2,
            sample_name=sample_name,
            output_dir=output_dir,
            log_file=log_file,
            logger=logger,
            sample_size=args.sample_size,
            seed=args.seed,
            threads=args.threads,
            skip_existing=args.skip_existing,
        )

        # Step 5: De novo assembly with SPAdes
        spades_output_dir = run_spades(
            sampled_fastq1=sampled_fastq1,
            sampled_fastq2=sampled_fastq2,
            sample_name=sample_name,
            output_dir=output_dir,
            threads=args.threads,
            log_file=log_file,
            logger=logger,
            kmers=args.kmers,
            memory=args.memory,
            skip_existing=args.skip_existing,
        )

        # Step 6 (optional): Organelle extraction with GetOrganelle
        getorg_output_dir: Optional[Path] = None
        if args.run_getorganelle:
            getorg_output_dir = run_getorganelle(
                spades_output_dir=spades_output_dir,
                sample_name=sample_name,
                output_dir=output_dir,
                threads=args.threads,
                log_file=log_file,
                logger=logger,
                organelle_type=args.organelle_type,
                skip_existing=args.skip_existing,
            )

        # Summary
        logger.info("Workflow completed successfully.")
        logger.info("Summary of outputs:")
        if args.accession:
            logger.info("  Accession:             %s", args.accession)
        logger.info("  Sample name:           %s", sample_name)
        logger.info("  Input FASTQ 1:         %s", fastq1)
        logger.info("  Input FASTQ 2:         %s", fastq2)
        logger.info("  Trimmed FASTQ 1:       %s", trimmed_fastq1)
        logger.info("  Trimmed FASTQ 2:       %s", trimmed_fastq2)
        logger.info("  fastp QC reports:      %s, %s", qc_html, qc_json)
        if args.sample_size > 0:
            logger.info("  Sampled FASTQ 1:       %s", sampled_fastq1)
            logger.info("  Sampled FASTQ 2:       %s", sampled_fastq2)
        logger.info("  SPAdes output dir:     %s", spades_output_dir)
        if getorg_output_dir is not None:
            logger.info("  GetOrganelle dir:      %s", getorg_output_dir)
        else:
            suggested_graph = spades_output_dir / "assembly_graph.fastg"
            suggested_out = output_dir / f"getorganelle_{sample_name}"
            logger.info(
                "  Next step (GetOrganelle): get_organelle_from_assembly.py -g %s -F %s -o %s -t %d",
                suggested_graph,
                args.organelle_type,
                suggested_out,
                args.threads,
            )
        logger.info("  Log file:              %s", log_file)
        return 0

    except (FileNotFoundError, ValueError, RuntimeError) as exc:
        logger.error("Workflow aborted: %s", exc)
        return 1
    finally:
        for handler in list(logger.handlers):
            handler.close()
            logger.removeHandler(handler)


if __name__ == "__main__":
    sys.exit(main())
