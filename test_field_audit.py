"""Exercise the field audit against hand-counted synthetic cases and real CLI I/O."""
import csv
import gzip
import hashlib
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

from audit_vcf_fields import audit, classify_gt

HERE = Path(__file__).resolve().parent
FIXTURE = HERE / "example/quality_fields.vcf"


class FieldAuditTests(unittest.TestCase):
    def test_genotype_states(self):
        expected = {"0/0": "reference_homozygous", "0|0": "reference_homozygous",
                    "0/1": "heterozygous", "1|0": "heterozygous", "1/1": "alternate_homozygous",
                    "./.": "missing", ".": "missing", "0/.": "partial", "0": "other_ploidy",
                    "0/1/1": "other_ploidy", "2/2": "invalid_biallelic_GT"}
        for gt, target in expected.items():
            self.assertEqual(classify_gt(gt), target)

    def test_cli_hand_counted_fields(self):
        before = FIXTURE.read_bytes()
        with tempfile.TemporaryDirectory() as temporary:
            out = Path(temporary) / "audit"
            process = subprocess.run([sys.executable, "-B", str(HERE / "audit_vcf_fields.py"),
                                      "--vcf", str(FIXTURE), "--output", str(out)],
                                     capture_output=True, check=True)
            self.assertEqual(json.loads(process.stdout)["genotype_cells"], 12)
            report = json.loads((out / "audit.json").read_text(encoding="utf-8"))
            self.assertEqual((report["records_read"], report["accepted_biallelic_PASS_SNPs"]), (3, 2))
            self.assertEqual(report["samples"], 6)
            self.assertTrue(report["complete_stream"])
            self.assertEqual(report["uncompressed_vcf_bytes_sha256"], hashlib.sha256(before).hexdigest())
            with (out / "field_availability.tsv").open(encoding="utf-8", newline="") as f:
                r = {v["reported_GT"]: v for v in csv.DictReader(f, delimiter="\t")}
            ref = r["reference_homozygous"]
            self.assertEqual([int(ref[k]) for k in ("cells", "GQ_available", "GQ_missing", "GQ_invalid", "RGQ_available")], [3, 1, 1, 1, 3])
            self.assertEqual([int(ref[k]) for k in ("GQ_ge20", "GQ_ge30", "GQ_unavailable_RGQ_available", "RGQ_only_ge30")], [1, 0, 2, 2])
            het = r["heterozygous"]
            self.assertEqual([int(het[k]) for k in ("cells", "GQ_ge20", "GQ_ge30", "DP_invalid")], [3, 3, 2, 1])
            alt = r["alternate_homozygous"]
            self.assertEqual([int(alt[k]) for k in ("cells", "GQ_missing", "GQ_invalid", "GQ_ge30")], [2, 0, 0, 1])
            self.assertEqual(float(alt["GQ_min"]), 0)
            self.assertEqual([int(r[g]["cells"]) for g in ("missing", "partial", "other_ploidy", "invalid_biallelic_GT")], [1, 1, 1, 1])
            self.assertEqual(FIXTURE.read_bytes(), before)

    def test_gzip_equivalence_and_prefix_scope(self):
        with tempfile.TemporaryDirectory() as temporary:
            base = Path(temporary)
            gz = base / "input.vcf.gz"
            with gzip.open(gz, "wb") as f:
                f.write(FIXTURE.read_bytes())
            a = audit(FIXTURE, base / "plain")
            b = audit(gz, base / "compressed")
            self.assertEqual(a["uncompressed_vcf_bytes_sha256"], b["uncompressed_vcf_bytes_sha256"])
            self.assertEqual((base / "plain/field_availability.tsv").read_bytes(), (base / "compressed/field_availability.tsv").read_bytes())
            partial = audit(gz, base / "prefix", 1)
            self.assertEqual((partial["records_read"], partial["genotype_cells"]), (1, 6))
            self.assertFalse(partial["complete_stream"])

    def test_existing_output_untouched(self):
        with tempfile.TemporaryDirectory() as temporary:
            out = Path(temporary) / "existing"
            out.mkdir()
            sentinel = out / "keep.txt"
            sentinel.write_text("keep", encoding="utf-8")
            with self.assertRaises(FileExistsError):
                audit(FIXTURE, out)
            self.assertEqual(sentinel.read_text(encoding="utf-8"), "keep")

    def test_malformed_sample_count_rejected(self):
        with tempfile.TemporaryDirectory() as temporary:
            base = Path(temporary)
            malformed = base / "bad.vcf"
            text = FIXTURE.read_text(encoding="utf-8")
            malformed.write_text(text.replace("\t0/0:12:.:99:0,45,120", ""), encoding="utf-8")
            with self.assertRaisesRegex(ValueError, "字段数"):
                audit(malformed, base / "no_result")
            self.assertFalse((base / "no_result").exists())


if __name__ == "__main__":
    unittest.main(verbosity=2)
