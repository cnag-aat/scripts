#!/usr/bin/env python3
"""End-to-end test of cnag_copy_data.py with a fake LIMS and fake production folders.

Run:  python3 tests/test_cnag_copy_data.py
Needs samtools and fastq_shorten_headers (set FASTQ_SHORTEN_HEADERS to its path
if it is not on PATH). Nothing outside a temporary folder is touched.
"""
import gzip
import hashlib
import os
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import cnag_copy_data as ccd  # noqa: E402

SHORTEN = os.environ.get("FASTQ_SHORTEN_HEADERS") or shutil.which("fastq_shorten_headers") \
    or str(HERE.parent.parent / "fastq_shorten_headers/target/release/fastq_shorten_headers")

API = "/lims/api/seq"


def md5(path):
    return hashlib.md5(Path(path).read_bytes()).hexdigest()


def write_md5(path):
    Path(f"{path}.md5").write_text(f"{md5(path)}  {Path(path).name}\n")


def fastq_records(n, long_headers=False):
    out = []
    for i in range(n):
        head = f"@read{i}"
        if long_headers:
            head += f" runid=abc read={i} ch=12 start_time=2026-01-01 flow_cell_id=PBI91072"
        out.append(f"{head}\nACGTACGTAC\n+\nIIIIIIIIII\n")
    return "".join(out)


class FakeLims:
    """Answers the handful of LIMS queries the script makes."""

    def __init__(self):
        self.subprojects = []
        self.lanes = {}        # subproject name -> [flowcell_lane_index records]
        self.samples = {}      # barcode -> sample record
        self.flowcells = {}    # name -> flowcell record
        self.uris = {}         # resource uri -> record

    def add_subproject(self, sid, name, app, study_id=1, study="Testus specius"):
        self.uris[f"{API}/application/{sid}/"] = {"name": app}
        rec = {"id": sid, "subproject_name": name, "application": f"{API}/application/{sid}/",
               "study": {"id": study_id, "name": study}, "lab_comments": "note\nline 2",
               "threshold_value": 1, "ready_for_sampleprep": True, "data_transfer_ready": True}
        self.subprojects.append(rec)
        self.uris[f"subproject/{sid}/"] = rec

    def add_lane(self, sp, flowcell, lane, index, barcode, machine, yield_mb=100, passfail=1,
                 fc_status=7):
        self.lanes.setdefault(sp, []).append({
            "flowcell_name": flowcell, "lane_number": lane, "index_compact_name": index,
            "library_name": "1234AB", "library": f"{API}/library/1/",
            "sample_barcode": barcode, "yield_pass_filt": yield_mb,
            "passfail": f"{API}/passfail/{passfail}/"})
        self.samples[barcode] = {"barcode": barcode, "name": f"S {barcode}",
                                 "organism": {"name": "Testus specius", "tax_id": 9606},
                                 "primary_material": f"{API}/primarymaterial/{barcode}"}
        self.uris[f"{API}/primarymaterial/{barcode}"] = {
            "barcode": f"FS{barcode}", "sex_erga": "FEMALE", "lifestage": "ADULT"}
        self.uris[f"{API}/library/1/"] = {"sample_prep_protocol": {"name": "Kit; v2"}}
        self.flowcells[flowcell] = {
            "machine_type": {"name": machine},
            "flowcell_status": f"{API}/flowcellstatus/{fc_status}",
            "read_length": {"length": 151, "pe_se": 2}}

    def get(self, path, **params):
        if path in self.uris:
            return self.uris[path]
        return {"objects": self.objects(path, **params)}

    def objects(self, path, **params):
        if path == "subproject/":
            return self.subprojects
        if path == "flowcell_lane_index/":
            return self.lanes.get(params["library__subprojects__subproject_name"], [])
        if path == "sample/":
            return [self.samples[params["barcode"]]] if "barcode" in params else []
        if path == "flowcell/":
            return [self.flowcells[params["name"]]]
        if path == "study/":
            return []
        raise KeyError(path)

    def first(self, path, **params):
        found = self.objects(path, **params)
        return found[0] if found else {}


class EndToEnd(unittest.TestCase):

    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp(prefix="ccd_test_"))
        self.addCleanup(shutil.rmtree, self.tmp, True)      # runs last
        self.addCleanup(subprocess.run, ["chmod", "-R", "u+w", str(self.tmp)])
        self.ill = self.tmp / "illumina"
        self.ont = self.tmp / "ont"
        self.revio = self.tmp / "revio"
        self.base = self.tmp / "production"
        self.out = self.tmp / "tables"
        ccd.FASTQ_SHORTEN_HEADERS = SHORTEN
        ccd.MIN_ONT_BASECALLED_BYTES = 0
        self.lims = FakeLims()
        ccd.Lims = lambda conf: self.lims

        # Illumina FASTQ pair (Hi-C) and an Illumina CRAM (WGS)
        self.lims.add_subproject(1, "TEST_01", "HiC")
        self.lims.add_lane("TEST_01", "FC1", 2, "90UDI", "ABA1", "NS6000")
        d = self.ill / "FC1" / "2" / "fastq"
        d.mkdir(parents=True)
        for mate in (1, 2):
            f = d / f"FC1_2_90UDI_{mate}.fastq.gz"
            f.write_bytes(gzip.compress(fastq_records(5).encode()))
            write_md5(f)
        self.lims.add_subproject(2, "TEST_02", "WG-Seq")
        self.lims.add_lane("TEST_02", "FC2", 1, "7UDI", "ABA2", "NovaSeqXPlus")
        d = self.ill / "FC2" / "1" / "fastq"
        d.mkdir(parents=True)
        sam = self.tmp / "x.sam"
        sam.write_text("@HD\tVN:1.6\tSO:unsorted\nr1\t4\t*\t0\t0\t*\t*\t0\t0\tACGT\tIIII\n")
        subprocess.run(["samtools", "view", "-C", "-o", str(d / "FC2_1_7UDI.cram"), str(sam)],
                       check=True)
        write_md5(d / "FC2_1_7UDI.cram")
        # a lane marked failed: must be skipped
        self.lims.add_lane("TEST_02", "FC2", 2, "7UDI", "ABA2", "NovaSeqXPlus", passfail=2)

        # ONT FASTQ run (long headers) and an ONT basecalled BAM
        self.lims.add_subproject(3, "TEST_03", "WG-Seq")
        self.lims.add_lane("TEST_03", "PBI91072", 1, "NA", "ABA3", "PromethION")
        run = self.ont / "p02" / "20260317_X_6642AL_ABA3_X2_1_PBI91072"
        run.mkdir(parents=True)
        f = run / "PBI91072_1_0.fastq.gz"
        f.write_bytes(gzip.compress(fastq_records(4, long_headers=True).encode()))
        write_md5(f)
        (run / "PBI91072_1_summary.csv").write_text(
            "Sample details\nN50,median_q\n25000,18.34\n")
        (run / "RunInfo").write_text("info\n")
        (run / "qc_plots" / "a").mkdir(parents=True)
        (run / "qc_plots" / "a" / "plot.png").write_text("png")
        (run / "pod5").mkdir()
        (run / "pod5" / "x.pod5").write_text("raw")
        (run / "alignONTqc.sbatch").write_text("no")
        self.lims.add_subproject(4, "TEST_04", "WG-Seq")
        self.lims.add_lane("TEST_04", "PAQ1", 1, "NA", "ABA4", "PromethION")
        bc = self.ont / "p01" / "20260101_PAQ1_Rebasecalling" / "bam"
        bc.mkdir(parents=True)
        subprocess.run(["samtools", "view", "-b", "-o", str(bc / "calls.bam"), str(sam)], check=True)

        # PacBio, barcoded
        self.lims.add_subproject(5, "TEST_05", "WG-Seq")
        self.lims.add_lane("TEST_05", "m84289_261112_125637_s3", 1, "bc2057", "ABA5", "Revio",
                           yield_mb=24000)
        cell = self.revio / "r84289_20261112_102116" / "1_B01"
        (cell / "hifi_reads").mkdir(parents=True)
        bam = cell / "hifi_reads" / "m84289_261112_125637_s3.hifi_reads.bc2057.bam"
        subprocess.run(["samtools", "view", "-b", "-o", str(bam), str(sam)], check=True)
        Path(f"{bam}.pbi").write_text("pbi")
        (cell / "statistics").mkdir()
        (cell / "statistics" / "m84289_261112_125637_s3.ccs_report.txt").write_text(
            "HiFi Read Length N50 : 18,000\nHiFi Yield (bp) : 99,000,000\n"
            "HiFi Read Quality (median) : Q32\n")

    def run_script(self, *extra):
        return ccd.main(["--basedir", str(self.base), "--out-dir", str(self.out), "--tag", "t",
                         "--illumina-root", str(self.ill), "--ont-root", str(self.ont / "p01"),
                         "--ont-root", str(self.ont / "p02"), "--revio-root", str(self.revio),
                         "--conf", "/dev/null", "--offline", "-t", "2", *extra])

    def table(self):
        lines = (self.out / "AAT_runs_t.tsv").read_text().splitlines()
        head = lines[0].split("\t")
        return [dict(zip(head, line.split("\t"))) for line in lines[1:]]

    def test_everything(self):
        self.assertEqual(self.run_script(), 0)
        root = self.base / "by_project"
        self.assertFalse((self.base / "copy").exists(), "nothing may go to copy/")
        species = root / "TEST_Testus_specius"

        # Illumina FASTQ copied under the new name, md5 rewritten with the new name
        f1 = species / "Illumina_HiC_FSABA1_S_ABA1" / "fastq" / "ABA1.S_ABA1.TEST_01.FC1.2.90UDI.1.fastq.gz"
        self.assertTrue(f1.exists())
        self.assertFalse(os.access(f1, os.W_OK), "copies are read-only")
        self.assertEqual(Path(f"{f1}.md5").read_text(), f"{md5(f1)}  {f1.name}\n")
        # Illumina CRAM copied as is (no FASTQ made)
        cram_dir = species / "Illumina_WGS_FSABA2_S_ABA2"
        self.assertTrue((cram_dir / "cram" / "ABA2.S_ABA2.TEST_02.FC2.1.7UDI.cram").exists())
        self.assertFalse((cram_dir / "fastq").exists())
        # ONT FASTQ: headers shortened, md5 recomputed, extras copied, pod5/sbatch not
        ont = species / "ONT_WGS_FSABA3_S_ABA3"
        fq = ont / "fastq" / "ABA3.S_ABA3.TEST_03.PBI91072.1.0.fastq.gz"
        text = gzip.decompress(fq.read_bytes()).decode()
        self.assertIn("@read0 runid=abc\n", text)
        self.assertNotIn("flow_cell_id", text)
        self.assertEqual(Path(f"{fq}.md5").read_text().split()[0], md5(fq))
        qc = ont / "qc" / "ABA3.S_ABA3.TEST_03.PBI91072.1.0"
        self.assertTrue((qc / "RunInfo").exists())
        self.assertTrue((qc / "qc_plots" / "a" / "plot.png").exists())
        self.assertFalse((qc / "pod5").exists())
        self.assertFalse((qc / "alignONTqc.sbatch").exists())
        # ONT BAM: copied and a FASTQ made
        ontb = species / "ONT_WGS_FSABA4_S_ABA4"
        self.assertTrue((ontb / "bam" / "ABA4.S_ABA4.TEST_04.PAQ1.1.0.bam").exists())
        self.assertTrue((ontb / "fastq" / "ABA4.S_ABA4.TEST_04.PAQ1.1.0.fastq.gz.md5").exists())
        # PacBio: BAM + pbi + statistics
        pb = species / "PacBio_WGS_FSABA5_S_ABA5"
        self.assertTrue((pb / "bam" / "ABA5.S_ABA5.TEST_05.m84289_261112_125637_s3.bam.pbi").exists())
        self.assertTrue((pb / "qc" / "ABA5.S_ABA5.TEST_05.m84289_261112_125637_s3" / "statistics").is_dir())

        rows = {r["subproject"]: r for r in self.table()}
        self.assertEqual(set(rows), {"TEST_01", "TEST_02", "TEST_03", "TEST_04", "TEST_05"},
                         "failed lane FC2/2 must be left out")
        self.assertEqual(rows["TEST_01"]["read_type"], "Hi-C")
        self.assertEqual(rows["TEST_01"]["instrument"], "Illumina NovaSeq 6000")
        self.assertEqual(rows["TEST_01"]["read_length"], "2x151")
        self.assertEqual(rows["TEST_01"]["lib_attr"], "LIBRARY_CONSTRUCTION_PROTOCOL: Kit, v2")
        self.assertEqual(rows["TEST_02"]["native_file_md5"],
                         md5(cram_dir / "cram" / "ABA2.S_ABA2.TEST_02.FC2.1.7UDI.cram"))
        self.assertEqual(rows["TEST_03"]["read_n50"], "25000")
        self.assertEqual(rows["TEST_03"]["read_quality"], "18.3")
        self.assertEqual(rows["TEST_04"]["forward_file_name"], "ABA4.S_ABA4.TEST_04.PAQ1.1.0.bam")
        self.assertNotEqual(rows["TEST_04"]["fastq_file_md5"], "-")
        self.assertEqual(rows["TEST_05"]["yield"], "24000000000", "barcoded cell: LIMS yield")
        self.assertEqual(rows["TEST_05"]["read_type"], "Hifi")
        self.assertEqual(len(rows["TEST_05"]), len(ccd.RUN_COLUMNS + ccd.EXTRA_COLUMNS))

        # second run: nothing to do, same table
        before = (self.out / "AAT_runs_t.tsv").read_text()
        mtime = f1.stat().st_mtime_ns
        self.assertEqual(self.run_script(), 0)
        self.assertEqual(f1.stat().st_mtime_ns, mtime)
        self.assertEqual((self.out / "AAT_runs_t.tsv").read_text(), before)

    def test_bad_source_md5_is_caught(self):
        src = self.ill / "FC1" / "2" / "fastq" / "FC1_2_90UDI_1.fastq.gz.md5"
        src.write_text("0" * 32 + "  x\n")
        self.assertEqual(self.run_script(), 1)
        dest = self.base / "by_project" / "TEST_Testus_specius" / "Illumina_HiC_FSABA1_S_ABA1" / "fastq"
        self.assertFalse(list(dest.glob("*.1.fastq.gz")), "no file under the final name")
        self.assertFalse(list(dest.glob("*.partial")))

    def test_dry_run_changes_nothing(self):
        self.assertEqual(self.run_script("--dry-run"), 0)
        self.assertFalse((self.base / "by_project").exists())

    def test_samples_table(self):
        table = self.tmp / "samples.tsv"
        table.write_text("Some title\n\nPrimary Material Barcode\tTolID\tAccNo_Biosample\tTaxon ID\n"
                         "FSABA1\tqqTesSpec1\tSAMEA1\t9606\n")
        self.assertEqual(self.run_script("--samples", str(table)), 0)
        row = next(r for r in self.table() if r["subproject"] == "TEST_01")
        self.assertEqual((row["tolid"], row["biosample_accession"]), ("qqTesSpec1", "SAMEA1"))

    def test_submitted_species_skipped(self):
        species = self.base / "by_project" / "TEST_Testus_specius"
        species.mkdir(parents=True)
        (species / "bioproject.txt").write_text("PRJEB1\n")
        self.assertEqual(self.run_script(), 0)
        self.assertEqual(sorted(p.name for p in species.iterdir()), ["bioproject.txt"])

    def test_submit_writes_one_job_per_study(self):
        self.lims.add_subproject(6, "OTHER_01", "WG-Seq", study_id=2, study="Other one")
        self.assertEqual(self.run_script("--submit", "--dry-run"), 0)
        jobs = sorted((self.out / "slurm").glob("*.sbatch"))
        self.assertEqual([j.name for j in jobs], ["copy_t.study1.sbatch", "copy_t.study2.sbatch"])
        text = jobs[0].read_text()
        self.assertIn("#SBATCH --account=sa_assembly", text)
        self.assertIn("--study 1", text)


if __name__ == "__main__":
    unittest.main(verbosity=2)
