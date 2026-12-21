"""A skipped LD window must be distinguishable from a crashed program or partial plot."""
from argparse import Namespace
from pathlib import Path
import subprocess
import tempfile
import unittest
from unittest.mock import patch

from workflow.scripts.stage09.run_local_ldblock import run_one


class LDPlotTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.folder = Path(tmp.name)
        self.row = dict(name="w1", QTL_ID="q", chrom=2, start=10, end=40)
        self.args = Namespace(container="singularity", sif="tools.sif", bind="/data", vcf_gz="panel.vcf.gz", max_snps=400)

    def test_tool_error_or_timeout_stops_the_stage(self):
        for error in [subprocess.CalledProcessError(2, "bcftools"), subprocess.TimeoutExpired("bcftools", 5)]:
            with patch("subprocess.run", side_effect=error), self.assertRaises(type(error)):
                run_one(self.row, self.args, self.folder)

    def test_one_site_has_a_reason_and_no_pdf(self):
        def slice_vcf(cmd, **kwargs):
            self.assertTrue(kwargs["check"])
            Path(cmd[cmd.index("-o")+1]).write_text("#header\nsite\n")
        with patch("subprocess.run", side_effect=slice_vcf) as run:
            self.assertIn("\tINSUFFICIENT_SNPS\tNA", run_one(self.row, self.args, self.folder))
            self.assertEqual(run.call_count, 1)

    def test_truncated_pdf_is_not_success(self):
        def tools(cmd, **kwargs):
            if "bcftools" in cmd:
                Path(cmd[cmd.index("-o")+1]).write_text("#header\nsite1\nsite2\n")
            elif "LDBlockShow" in cmd:
                self.assertTrue(kwargs["check"])
                (self.folder / "w1.pdf").write_bytes(b"%PDF-1.4\n" + b"0" * 2000)
        with patch("subprocess.run", side_effect=tools), self.assertRaisesRegex(ValueError, "PDF"):
            run_one(self.row, self.args, self.folder)
        with self.assertRaises(FileExistsError):
            run_one(self.row, self.args, self.folder)
