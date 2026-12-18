"""
Tests for scripts/prepare_vcf_variants.py (standard library only; the
indexed-VCF tests below additionally need pysam, which is optional for the
script itself -- see TestIndexedAccess, skipped automatically if missing).

    python3 -m unittest tests/test_prepare_vcf_variants.py -v
"""
import csv
import gzip
import io
import os
import sys
import tempfile
import unittest
from contextlib import redirect_stdout

try:
    import pysam
    HAVE_PYSAM = True
except ImportError:
    HAVE_PYSAM = False

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "scripts"))
import prepare_vcf_variants as pv  # noqa: E402

MIRGENEDB = "chr19\t1000\t1060\tHsa-Mir-1-P1_pre\t.\t+\n"
GFF = ("##gff-version 3\n"
       "chr19\t.\tmiRNA_primary_transcript\t5001\t5080\t.\t-\t.\tID=MI0000001;Alias=MI0000001;Name=hsa-mir-x\n")
VCF = """##fileformat=VCFv4.2
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\tS3
19\t1001\trs1\tA\tG,T\t50\tPASS\t.\tGT\t0/1\t1/1\t0/2
19\t1100\t.\tC\tT\t50\tPASS\t.\tGT\t0/1\t0/0\t0/0
19\t1121\t.\tC\tT\t50\tPASS\t.\tGT\t0/1\t0/0\t0/0
19\t5010\t.\tG\tGA\t50\tPASS\t.\tGT\t0|1\t0|0\t./.
19\t5020\t.\tT\tC\t50\tLowQual\t.\tGT\t0/1\t0/0\t0/0
19\t5030\t.\tT\tC\t50\tPASS\t.\tGT\t0/0\t0/0\t0/0
19\t9000\t.\tA\tG\t50\tPASS\t.\tGT\t0/1\t0/0\t0/0
20\t1001\t.\tA\tG\t50\tPASS\t.\tGT\t0/1\t0/0\t0/0
"""


class TestHelpers(unittest.TestCase):
    def test_norm_and_region(self):
        self.assertEqual(pv.norm_chrom("19"), "chr19")
        self.assertEqual(pv.norm_chrom("chrX"), "chrX")
        self.assertEqual(pv.norm_chrom("MT"), "chrM")
        self.assertEqual(pv.parse_region("19"), ("chr19", None, None))
        self.assertEqual(pv.parse_region("chr19:1,000-2,000"), ("chr19", 1000, 2000))

    def test_class(self):
        self.assertEqual(pv.variant_class("A", "G"), "SNV")
        self.assertEqual(pv.variant_class("G", "GA"), "indel")
        self.assertEqual(pv.variant_class("AC", "GT"), "mnv")
        self.assertEqual(pv.variant_class("A", "<DEL>"), "other")

    def test_genotypes(self):
        s = ["0/1", "1/1", "0/2", "./.", "1|0"]
        self.assertEqual(pv.count_genotypes("GT", s, 1), (3, 2, 1, 4, 8))
        self.assertEqual(pv.count_genotypes("GT", s, 2), (1, 1, 0, 1, 8))
        self.assertIsNone(pv.count_genotypes("DP", ["10"], 1))

    def test_reach(self):
        r = pv.Reach([("chr19", 940, 1120, "a"), ("chr19", 5000, 5080, "b"), ("chr19", 1000, 1060, "c")])
        self.assertEqual(r.names("chr19", 1001), ["a", "c"])
        self.assertEqual(r.names("chr19", 1120), ["a"])
        self.assertEqual(r.names("chr19", 1121), [])
        self.assertEqual(r.names("chr19", 5080), ["b"])
        self.assertEqual(r.names("chr1", 1001), [])


class TestEndToEnd(unittest.TestCase):
    def run_it(self, gz, extra=()):
        d = tempfile.mkdtemp()
        os.makedirs(os.path.join(d, "data", "raw"))
        open(os.path.join(d, "data", "raw", "mirgenedb.bed"), "w").write(MIRGENEDB)
        open(os.path.join(d, "data", "raw", "hsa_mirbase.gff3"), "w").write(GFF)
        vcf = os.path.join(d, "x.vcf.gz" if gz else "x.vcf")
        if gz:
            with gzip.open(vcf, "wt") as fh:
                fh.write(VCF)
        else:
            open(vcf, "w").write(VCF)
        out = os.path.join(d, "out")
        buf = io.StringIO()
        with redirect_stdout(buf):
            pv.main(["--base", d, "--vcf", vcf, "--region", "chr19", "--outdir", out, *extra])
        return d, out, buf.getvalue()

    def test_outputs(self):
        for gz in (False, True):
            d, out, log = self.run_it(gz, ["--carriers-out", os.path.join(tempfile.mkdtemp(), "carriers.tsv")])
            rows = {r["mut_id"]: r for r in csv.DictReader(open(os.path.join(out, "vcf_variants.tsv")), delimiter="\t")}
            self.assertEqual(set(rows), {"chr19:1001:A>G", "chr19:1001:A>T", "chr19:1100:C>T", "chr19:5010:G>GA"})
            self.assertEqual(rows["chr19:1001:A>G"]["gene"], "Hsa-Mir-1-P1_pre")
            self.assertEqual(rows["chr19:1001:A>G"]["n_carriers"], "2")
            self.assertEqual(rows["chr19:5010:G>GA"]["variant_class"], "indel")
            self.assertEqual(rows["chr19:5010:G>GA"]["gene"], "hsa-mir-x")
            cnt = {r["mut_id"]: r for r in csv.DictReader(open(os.path.join(out, "vcf_cohort_counts.tsv")), delimiter="\t")}
            self.assertEqual((cnt["chr19:1001:A>G"]["ac"], cnt["chr19:1001:A>G"]["an"]), ("3", "6"))
            self.assertEqual(cnt["chr19:1001:A>G"]["n_hom"], "1")
            self.assertIn("dropped: FILTER not PASS: 1", log)
            self.assertIn("dropped: no carrier in the samples: 1", log)
            self.assertIn("dropped: outside miRNA reach: 2", log)
            # no sample IDs in the main outputs
            for name in ("vcf_variants.tsv", "vcf_cohort_counts.tsv", "vcf_inventory.txt"):
                txt = open(os.path.join(out, name)).read()
                self.assertNotIn("S1", txt)

    def test_dry_run_writes_nothing(self):
        d, out, log = self.run_it(False, ["--dry-run"])
        self.assertFalse(os.path.exists(out))
        self.assertIn("[DRY-RUN]", log)

    def test_stage1_reads_table(self):
        d, out, _ = self.run_it(False)
        with open(os.path.join(out, "vcf_variants.tsv"), newline="") as fh:
            r = next(csv.DictReader(fh, delimiter="\t"))
        for k in ("mut_id", "gene", "chrom", "pos", "ref", "alt", "variant_class"):
            self.assertIn(k, r)


@unittest.skipUnless(HAVE_PYSAM, "pysam not installed -- indexed path is optional, falls back fine")
class TestIndexedAccess(unittest.TestCase):
    """Real bgzip + tabix index, not plain gzip -- VariantFile/TabixFile need
    genuine BGZF blocks, which gzip.open (used by the other tests) does not
    produce."""

    def _make_indexed_vcf(self, d):
        plain = os.path.join(d, "y.vcf")
        open(plain, "w").write(VCF)
        bgz = plain + ".gz"
        pysam.tabix_compress(plain, bgz, force=True)
        pysam.tabix_index(bgz, preset="vcf", force=True)
        return bgz

    def test_indexed_matches_sequential(self):
        d1, out1, log1 = TestEndToEnd().run_it(gz=False)  # sequential, uncompressed, ground truth
        d2 = tempfile.mkdtemp()
        os.makedirs(os.path.join(d2, "data", "raw"))
        open(os.path.join(d2, "data", "raw", "mirgenedb.bed"), "w").write(MIRGENEDB)
        open(os.path.join(d2, "data", "raw", "hsa_mirbase.gff3"), "w").write(GFF)
        bgz = self._make_indexed_vcf(d2)
        out2 = os.path.join(d2, "out")
        buf = io.StringIO()
        with redirect_stdout(buf):
            pv.main(["--base", d2, "--vcf", bgz, "--region", "chr19", "--outdir", out2])
        log2 = buf.getvalue()
        self.assertIn("indexed access: yes", log2)
        self.assertIn("indexed access: no", log1)  # ground truth run had no index at all
        for name in ("vcf_variants.tsv", "vcf_cohort_counts.tsv"):
            with open(os.path.join(out1, name)) as f1, open(os.path.join(out2, name)) as f2:
                self.assertEqual(f1.read(), f2.read(), f"{name} differs between sequential and indexed paths")

    def test_falls_back_without_index_file(self):
        """Same bgzip file, but with its .tbi removed -- must still work, via
        the sequential scan, with no error."""
        d = tempfile.mkdtemp()
        os.makedirs(os.path.join(d, "data", "raw"))
        open(os.path.join(d, "data", "raw", "mirgenedb.bed"), "w").write(MIRGENEDB)
        open(os.path.join(d, "data", "raw", "hsa_mirbase.gff3"), "w").write(GFF)
        bgz = self._make_indexed_vcf(d)
        os.remove(bgz + ".tbi")
        out = os.path.join(d, "out")
        buf = io.StringIO()
        with redirect_stdout(buf):
            rc = pv.main(["--base", d, "--vcf", bgz, "--region", "chr19", "--outdir", out])
        self.assertEqual(rc, 0)
        self.assertIn("indexed access: no", buf.getvalue())
        rows = {r["mut_id"] for r in csv.DictReader(open(os.path.join(out, "vcf_variants.tsv")), delimiter="\t")}
        self.assertEqual(rows, {"chr19:1001:A>G", "chr19:1001:A>T", "chr19:1100:C>T", "chr19:5010:G>GA"})


if __name__ == "__main__":
    unittest.main()
