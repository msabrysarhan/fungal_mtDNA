"""Unit tests for assembly_workflow.py."""

from __future__ import annotations

import contextlib
import gzip
import io
import os
import subprocess
import tempfile
import unittest
from pathlib import Path
from unittest import mock

import assembly_workflow as aw


class TestArgumentParsing(unittest.TestCase):
    """Tests for CLI parsing and fail-fast validation."""

    def test_accession_defaults(self) -> None:
        args = aw.parse_and_validate_args(["--accession", "SRR4063847", "--output", "out"])
        self.assertEqual(args.accession, "SRR4063847")
        self.assertEqual(args.sample_name, "SRR4063847")
        self.assertEqual(args.threads, 1)
        self.assertEqual(args.sample_size, aw.DEFAULT_SAMPLE_SIZE)
        self.assertEqual(args.seed, aw.DEFAULT_SEED)
        self.assertEqual(args.kmers, aw.DEFAULT_KMERS)
        self.assertFalse(args.run_getorganelle)

    def test_backward_compatible_short_flags(self) -> None:
        args = aw.parse_and_validate_args(
            ["-f1", "r1.fastq.gz", "-f2", "r2.fastq.gz", "-n", "my_sample", "-o", "out/", "-t", "4"]
        )
        self.assertEqual(args.fastq1, "r1.fastq.gz")
        self.assertEqual(args.fastq2, "r2.fastq.gz")
        self.assertEqual(args.sample_name, "my_sample")
        self.assertEqual(args.threads, 4)

    def test_sample_name_hyphen_alias(self) -> None:
        args = aw.parse_and_validate_args(
            ["-a", "SRR4063847", "--sample-name", "fungus_a", "-o", "out"]
        )
        self.assertEqual(args.sample_name, "fungus_a")

    def _assert_parse_error(self, argv) -> None:
        with contextlib.redirect_stderr(io.StringIO()):
            with self.assertRaises(SystemExit) as ctx:
                aw.parse_and_validate_args(argv)
        self.assertEqual(ctx.exception.code, 2)

    def test_mutually_exclusive_accession_and_fastq(self) -> None:
        self._assert_parse_error(["-a", "SRR4063847", "-f1", "a.fq", "-f2", "b.fq", "-o", "out"])

    def test_missing_second_fastq(self) -> None:
        self._assert_parse_error(["-f1", "a.fq", "-o", "out"])

    def test_missing_all_inputs(self) -> None:
        self._assert_parse_error(["-o", "out"])

    def test_invalid_threads(self) -> None:
        self._assert_parse_error(["-a", "SRR4063847", "-o", "out", "-t", "0"])

    def test_invalid_sample_size(self) -> None:
        self._assert_parse_error(["-a", "SRR4063847", "-o", "out", "--sample-size", "-5"])

    def test_invalid_kmers(self) -> None:
        for bad in ("21,32,55", "55,33,21", "abc", "129", "21,21"):
            with self.subTest(kmers=bad):
                self._assert_parse_error(["-a", "SRR4063847", "-o", "out", "--kmers", bad])

    def test_invalid_sample_name_path_traversal(self) -> None:
        for bad in ("../evil", "foo/bar", "bad name"):
            with self.subTest(sample_name=bad):
                self._assert_parse_error(["-a", "SRR4063847", "-n", bad, "-o", "out"])


class TestToolRequirements(unittest.TestCase):
    """Tests for conditional external tool checks."""

    def test_local_fastq_does_not_require_fastq_dl_or_bowtie2(self) -> None:
        args = aw.parse_and_validate_args(["-f1", "a.fq", "-f2", "b.fq", "-o", "out"])
        tools = aw.required_tools_for_args(args)
        self.assertEqual(tools, ["fastp", "seqtk", "spades.py"])
        self.assertNotIn("fastq-dl", tools)
        self.assertNotIn("bowtie2", tools)

    def test_accession_with_no_sampling_and_getorganelle(self) -> None:
        args = aw.parse_and_validate_args(
            ["-a", "SRR4063847", "-o", "out", "--sample-size", "0", "--run-getorganelle"]
        )
        tools = aw.required_tools_for_args(args)
        self.assertEqual(tools, ["fastq-dl", "fastp", "spades.py", "get_organelle_from_assembly.py"])
        self.assertNotIn("seqtk", tools)


class TestDownloadResolution(unittest.TestCase):
    """Tests for fastq-dl filename resolution and download behavior."""

    def setUp(self) -> None:
        self.tmp = tempfile.TemporaryDirectory()
        self.out_dir = Path(self.tmp.name)
        self.log_file = self.out_dir / "test.log"
        self.logger = aw.setup_logger(self.log_file)

    def tearDown(self) -> None:
        for h in list(self.logger.handlers):
            h.close()
            self.logger.removeHandler(h)
        self.tmp.cleanup()

    def test_resolves_accession_named_fastqs_when_sample_name_differs(self) -> None:
        """Regression test: fastq-dl outputs <accession>_1/2.fastq.gz even when --prefix is <sample_name>."""
        r1 = self.out_dir / "SRR4063847_1.fastq.gz"
        r2 = self.out_dir / "SRR4063847_2.fastq.gz"

        def fake_run(cmd, check, stdout, stderr):
            r1.write_bytes(b"fake-r1")
            r2.write_bytes(b"fake-r2")
            (self.out_dir / "mlp_98AG31_v1-run-info.tsv").write_text(
                "run_accession\nSRR4063847\n", encoding="utf-8"
            )
            return subprocess.CompletedProcess(cmd, 0)

        with mock.patch("subprocess.run", side_effect=fake_run) as mock_run:
            found_r1, found_r2 = aw.download_reads(
                accession="SRR4063847",
                output_dir=self.out_dir,
                sample_name="mlp_98AG31_v1",
                threads=4,
                log_file=self.log_file,
                logger=self.logger,
            )

        mock_run.assert_called_once()
        self.assertEqual(found_r1, r1)
        self.assertEqual(found_r2, r2)

    def test_empty_existing_files_are_not_skipped(self) -> None:
        (self.out_dir / "SRR123_1.fastq.gz").write_bytes(b"")
        (self.out_dir / "SRR123_2.fastq.gz").write_bytes(b"")

        def fake_run(cmd, check, stdout, stderr):
            (self.out_dir / "SRR123_1.fastq.gz").write_bytes(b"nonempty1")
            (self.out_dir / "SRR123_2.fastq.gz").write_bytes(b"nonempty2")
            return subprocess.CompletedProcess(cmd, 0)

        with mock.patch("subprocess.run", side_effect=fake_run) as mock_run:
            r1, r2 = aw.download_reads(
                accession="SRR123",
                output_dir=self.out_dir,
                sample_name="SRR123",
                threads=2,
                log_file=self.log_file,
                logger=self.logger,
            )

        mock_run.assert_called_once()
        self.assertEqual(r1.stat().st_size, 9)
        self.assertEqual(r2.stat().st_size, 9)

    def test_resolves_single_run_from_run_info_tsv(self) -> None:
        (self.out_dir / "my_sample-run-info.tsv").write_text(
            "experiment_accession\trun_accession\nSRX999\tSRR777\n", encoding="utf-8"
        )
        r1 = self.out_dir / "SRR777_1.fastq.gz"
        r2 = self.out_dir / "SRR777_2.fastq.gz"
        r1.write_bytes(b"r1")
        r2.write_bytes(b"r2")

        found = aw.find_downloaded_fastqs("SRX999", "my_sample", self.out_dir)
        self.assertEqual(found, (r1, r2))

    def test_multi_run_accession_raises_clear_error(self) -> None:
        (self.out_dir / "study-run-info.tsv").write_text(
            "run_accession\nSRR1\nSRR2\n", encoding="utf-8"
        )
        with self.assertRaises(RuntimeError) as ctx:
            aw.find_downloaded_fastqs("PRJNA123", "study", self.out_dir)
        self.assertIn("2 runs", str(ctx.exception))

    def test_single_end_download_raises_clear_error(self) -> None:
        (self.out_dir / "SRR555.fastq.gz").write_bytes(b"single-end")
        with self.assertRaises(RuntimeError) as ctx:
            aw.find_downloaded_fastqs("SRR555", "SRR555", self.out_dir)
        self.assertIn("single-end", str(ctx.exception))


class TestSubsamplingAndSpades(unittest.TestCase):
    """Tests for seqtk subsampling pipeline safety, SPAdes flags, and GetOrganelle."""

    def setUp(self) -> None:
        self.tmp = tempfile.TemporaryDirectory()
        self.out_dir = Path(self.tmp.name)
        self.log_file = self.out_dir / "test.log"
        self.logger = aw.setup_logger(self.log_file)
        self.r1 = self.out_dir / "in_1.fastq.gz"
        self.r2 = self.out_dir / "in_2.fastq.gz"
        self.r1.write_bytes(b"@r1\nACGT\n+\nIIII\n")
        self.r2.write_bytes(b"@r2\nTGCA\n+\nIIII\n")

    def tearDown(self) -> None:
        for h in list(self.logger.handlers):
            h.close()
            self.logger.removeHandler(h)
        self.tmp.cleanup()

    def test_seqtk_failure_not_masked_by_gzip(self) -> None:
        """Regression test: if seqtk fails while gzip exits 0, sample_reads must raise RuntimeError."""
        fake_seqtk = mock.MagicMock()
        fake_seqtk.stdout = io.BytesIO(b"")
        fake_seqtk.wait.return_value = 1

        fake_comp = mock.MagicMock()
        fake_comp.wait.return_value = 0

        with mock.patch("shutil.which", side_effect=lambda x: "/usr/bin/gzip" if x == "gzip" else None), \
             mock.patch("subprocess.Popen", side_effect=[fake_seqtk, fake_comp]):
            with self.assertRaises(RuntimeError) as ctx:
                aw.sample_reads(
                    self.r1,
                    self.r2,
                    "sample",
                    self.out_dir,
                    self.log_file,
                    self.logger,
                    sample_size=100,
                )

        self.assertIn("seqtk failed", str(ctx.exception))
        self.assertFalse((self.out_dir / "sample_sampled_1.fastq.gz").exists())
        self.assertFalse((self.out_dir / "sample_sampled_1.fastq.gz.tmp").exists())

    def test_python_gzip_fallback_produces_valid_gzip(self) -> None:
        fake_seqtk = mock.MagicMock()
        fake_seqtk.stdout = io.BytesIO(b"@read1\nACGTACGT\n+\nIIIIIIII\n")
        fake_seqtk.wait.return_value = 0

        out_path = self.out_dir / "out_1.fastq.gz"
        with mock.patch("shutil.which", return_value=None), \
             mock.patch("subprocess.Popen", return_value=fake_seqtk):
            aw._subsample_single_fastq(
                self.r1, out_path, 100, 100, 1, self.log_file, self.logger
            )

        self.assertTrue(out_path.is_file())
        with gzip.open(out_path, "rb") as gz:
            self.assertEqual(gz.read(), b"@read1\nACGTACGT\n+\nIIIIIIII\n")

    def test_sample_size_zero_skips_seqtk(self) -> None:
        s1, s2 = aw.sample_reads(
            self.r1, self.r2, "sample", self.out_dir, self.log_file, self.logger, sample_size=0
        )
        self.assertEqual((s1, s2), (self.r1, self.r2))

    def test_spades_gfa11_autodetection(self) -> None:
        captured_cmds = []

        def fake_run(cmd, check, stdout, stderr):
            captured_cmds.append(cmd)
            spades_dir = Path(cmd[cmd.index("-o") + 1])
            spades_dir.mkdir(parents=True, exist_ok=True)
            (spades_dir / "assembly_graph.fastg").write_text(">EDGE_1\nACGT\n", encoding="utf-8")
            return subprocess.CompletedProcess(cmd, 0)

        with mock.patch("assembly_workflow.spades_supports_gfa11", return_value=True), \
             mock.patch("subprocess.run", side_effect=fake_run):
            aw.run_spades(
                self.r1, self.r2, "s4", self.out_dir, 4, self.log_file, self.logger, memory=16
            )

        self.assertIn("--gfa11", captured_cmds[0])
        self.assertIn("-m", captured_cmds[0])
        self.assertIn("16", captured_cmds[0])

        captured_cmds.clear()
        with mock.patch("assembly_workflow.spades_supports_gfa11", return_value=False), \
             mock.patch("subprocess.run", side_effect=fake_run):
            aw.run_spades(
                self.r1, self.r2, "s3", self.out_dir, 4, self.log_file, self.logger
            )

        self.assertNotIn("--gfa11", captured_cmds[0])
        self.assertNotIn("-m", captured_cmds[0])

    def test_getorganelle_requires_assembly_graph(self) -> None:
        missing_spades = self.out_dir / "spades_missing"
        missing_spades.mkdir()
        with self.assertRaises(FileNotFoundError):
            aw.run_getorganelle(
                missing_spades, "missing", self.out_dir, 2, self.log_file, self.logger
            )


class TestEndToEndMain(unittest.TestCase):
    """End-to-end tests of main() with mocked external binaries."""

    def test_local_fastqs_inside_output_dir_with_trailing_slash_and_spaces(self) -> None:
        """Regression test: trailing slash on --output and spaces in paths must not fail or SameFileError."""
        with tempfile.TemporaryDirectory() as base:
            out_dir = Path(base) / "my output dir"
            out_dir.mkdir()
            r1 = out_dir / "sample 1_R1.fastq.gz"
            r2 = out_dir / "sample 1_R2.fastq.gz"
            r1.write_bytes(b"r1data")
            r2.write_bytes(b"r2data")

            def fake_run(cmd, check=False, stdout=None, stderr=None, capture_output=False, text=False, timeout=None):
                exe = cmd[0]
                if "--version" in cmd or "--help" in cmd or cmd == ["seqtk"]:
                    return subprocess.CompletedProcess(cmd, 0, stdout="v4.0.0 --gfa11\n", stderr="")
                if exe == "fastp":
                    Path(cmd[cmd.index("--out1") + 1]).write_bytes(b"trimmed1")
                    Path(cmd[cmd.index("--out2") + 1]).write_bytes(b"trimmed2")
                    Path(cmd[cmd.index("-j") + 1]).write_text("{}", encoding="utf-8")
                    Path(cmd[cmd.index("-h") + 1]).write_text("<html/>", encoding="utf-8")
                elif exe == "spades.py":
                    spades_out = Path(cmd[cmd.index("-o") + 1])
                    spades_out.mkdir(parents=True, exist_ok=True)
                    (spades_out / "assembly_graph.fastg").write_text(">E1\nACGT\n", encoding="utf-8")
                elif exe == "get_organelle_from_assembly.py":
                    go_out = Path(cmd[cmd.index("-o") + 1])
                    go_out.mkdir(parents=True, exist_ok=True)
                    (go_out / "fungus_mt.K89.complete.graph1.1.path_sequence.fasta").write_text(
                        ">mt\nACGT\n", encoding="utf-8"
                    )
                return subprocess.CompletedProcess(cmd, 0)

            with mock.patch("shutil.which", side_effect=lambda t: f"/usr/local/bin/{t}"), \
                 mock.patch("subprocess.run", side_effect=fake_run):
                exit_code = aw.main(
                    [
                        "--fastq1",
                        str(r1),
                        "--fastq2",
                        str(r2),
                        "--sample_name",
                        "test_fungus",
                        "--output",
                        f"{out_dir}{os.sep}",
                        "--threads",
                        "2",
                        "--sample-size",
                        "0",
                        "--run-getorganelle",
                    ]
                )

            self.assertEqual(exit_code, 0)
            self.assertTrue((out_dir / "spades_test_fungus" / "assembly_graph.fastg").is_file())
            self.assertTrue(
                (out_dir / "getorganelle_test_fungus" / "fungus_mt.K89.complete.graph1.1.path_sequence.fasta").is_file()
            )

    def test_dry_run_exits_zero_without_running_pipeline(self) -> None:
        with tempfile.TemporaryDirectory() as base:
            out_dir = Path(base) / "dry_out"

            def fake_version_run(cmd, **kwargs):
                return subprocess.CompletedProcess(cmd, 0, stdout="1.0.0\n", stderr="")

            with mock.patch("shutil.which", side_effect=lambda t: f"/usr/bin/{t}"), \
                 mock.patch("subprocess.run", side_effect=fake_version_run):
                exit_code = aw.main(["-a", "SRR4063847", "-o", str(out_dir), "--dry-run"])

            self.assertEqual(exit_code, 0)
            self.assertFalse((out_dir / "spades_SRR4063847").exists())

    def test_identical_fastq_files_rejected(self) -> None:
        with tempfile.TemporaryDirectory() as base:
            fq = Path(base) / "same.fastq.gz"
            fq.write_bytes(b"data")
            with contextlib.redirect_stderr(io.StringIO()):
                exit_code = aw.main(["-f1", str(fq), "-f2", str(fq), "-o", str(Path(base) / "out")])
            self.assertEqual(exit_code, 1)

    def test_skip_existing_reuses_all_nonempty_outputs(self) -> None:
        with tempfile.TemporaryDirectory() as base:
            out_dir = Path(base) / "resume_out"
            out_dir.mkdir()
            # Pre-populate outputs for every step
            (out_dir / "SRR4063847_1.fastq.gz").write_bytes(b"raw1")
            (out_dir / "SRR4063847_2.fastq.gz").write_bytes(b"raw2")
            (out_dir / "mlp_trimmed_1.fastq.gz").write_bytes(b"trim1")
            (out_dir / "mlp_trimmed_2.fastq.gz").write_bytes(b"trim2")
            (out_dir / "mlp_sampled_1.fastq.gz").write_bytes(b"samp1")
            (out_dir / "mlp_sampled_2.fastq.gz").write_bytes(b"samp2")
            spades_dir = out_dir / "spades_mlp"
            spades_dir.mkdir()
            (spades_dir / "assembly_graph.fastg").write_text(">E1\nACGT\n", encoding="utf-8")
            go_dir = out_dir / "getorganelle_mlp"
            go_dir.mkdir()
            (go_dir / "fungus_mt.K89.complete.graph1.1.path_sequence.fasta").write_text(
                ">mt\nACGT\n", encoding="utf-8"
            )

            executed_pipeline_cmds = []

            def fake_run(cmd, **kwargs):
                if "--version" in cmd or "--help" in cmd or cmd == ["seqtk"]:
                    return subprocess.CompletedProcess(cmd, 0, stdout="1.0.0\n", stderr="")
                executed_pipeline_cmds.append(cmd)
                return subprocess.CompletedProcess(cmd, 0)

            with mock.patch("shutil.which", side_effect=lambda t: f"/usr/bin/{t}"), \
                 mock.patch("subprocess.run", side_effect=fake_run), \
                 mock.patch("subprocess.Popen") as mock_popen:
                exit_code = aw.main(
                    [
                        "--accession",
                        "SRR4063847",
                        "--sample_name",
                        "mlp",
                        "--output",
                        str(out_dir),
                        "--run-getorganelle",
                        "--skip-existing",
                    ]
                )

            self.assertEqual(exit_code, 0)
            self.assertEqual(executed_pipeline_cmds, [])
            mock_popen.assert_not_called()

    def test_accession_end_to_end_with_different_sample_name(self) -> None:
        with tempfile.TemporaryDirectory() as base:
            out_dir = Path(base) / "acc_out"

            def fake_run(cmd, check=False, stdout=None, stderr=None, capture_output=False, text=False, timeout=None):
                exe = cmd[0]
                if "--version" in cmd or "--help" in cmd or cmd == ["seqtk"]:
                    return subprocess.CompletedProcess(cmd, 0, stdout="v4.0.0 --gfa11\n", stderr="")
                if exe == "fastq-dl":
                    outdir = Path(cmd[cmd.index("--outdir") + 1])
                    acc = cmd[cmd.index("-a") + 1]
                    prefix = cmd[cmd.index("--prefix") + 1]
                    (outdir / f"{acc}_1.fastq.gz").write_bytes(b"r1")
                    (outdir / f"{acc}_2.fastq.gz").write_bytes(b"r2")
                    (outdir / f"{prefix}-run-info.tsv").write_text(f"run_accession\n{acc}\n", encoding="utf-8")
                elif exe == "fastp":
                    Path(cmd[cmd.index("--out1") + 1]).write_bytes(b"t1")
                    Path(cmd[cmd.index("--out2") + 1]).write_bytes(b"t2")
                    Path(cmd[cmd.index("-j") + 1]).write_text("{}", encoding="utf-8")
                    Path(cmd[cmd.index("-h") + 1]).write_text("<html/>", encoding="utf-8")
                elif exe == "spades.py":
                    spades_out = Path(cmd[cmd.index("-o") + 1])
                    spades_out.mkdir(parents=True, exist_ok=True)
                    (spades_out / "assembly_graph.fastg").write_text(">E1\nACGT\n", encoding="utf-8")
                return subprocess.CompletedProcess(cmd, 0)

            with mock.patch("shutil.which", side_effect=lambda t: f"/usr/bin/{t}"), \
                 mock.patch("subprocess.run", side_effect=fake_run):
                exit_code = aw.main(
                    [
                        "--accession",
                        "SRR4063847",
                        "--sample_name",
                        "mlp_98AG31_v1",
                        "--output",
                        str(out_dir),
                        "--threads",
                        "4",
                        "--sample-size",
                        "0",
                    ]
                )

            self.assertEqual(exit_code, 0)
            self.assertTrue((out_dir / "spades_mlp_98AG31_v1" / "assembly_graph.fastg").is_file())


if __name__ == "__main__":
    unittest.main()
