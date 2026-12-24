#!/usr/bin/env python3
"""Prepare an assembly for submission to ENA with webin-cli.

Writes, from an assembly FASTA and the chromosome.list.csv of pretext-to-asm:
  NAME.asm.fa.gz                the FASTA (nuclear + mitogenome), headers cut to the name
  NAME.chromosome.list.txt.gz   CHROMOSOME_LIST  (name, chromosome, type[, location])
  NAME.unlocalized.txt.gz       UNLOCALISED_LIST (name, chromosome), if there are unlocs
  NAME.assembly_manifest.txt    the manifest
and prints the webin-cli commands to validate and submit it. It submits nothing itself.

Only the sequence name (the first word of a header) reaches the output files; the
description after it is dropped. The names in the lists are checked against the FASTA
before the manifest is written.

Python rewrite of assembly_manifest.pl, with the same options (one or two dashes).
Standard library only; gfastats is not needed. Uses pigz if it is on the PATH.

Examples:
  assembly_manifest.py --name rPsaAlg3_hap1.1 --assembly rPsaAlg3.hap1.fa --mito rPsaAlg3_MT.fa \\
      --chr rPsaAlg3.hap1.chromosome.list.csv --runs-table rPsaAlg3.runs.tsv \\
      --sample SAMEAXXXXXXX --project PRJEBXXXXX --runs ERRXXXXXXX,ERRXXXXXXX

  hap2: no mitogenome, and coverage over the length of hap1:
  assembly_manifest.py --name rPsaAlg3_hap2.1 --assembly rPsaAlg3.hap2.fa \\
      --chr rPsaAlg3.hap2.chromosome.list.csv --runs-table rPsaAlg3.runs.tsv \\
      --genome-length 1400000000 --sample ... --project ... --runs ...

chromosome.list.csv has the lines  sequence,chromosome,yes|no  where "no" marks an
unlocalised sequence. Sequences of the FASTA that are not in it are unplaced.

Site settings (option > environment variable > default for the CNAG assembly team):
  --webin NAME|FILE     $WEBIN_ACCOUNT      CNAG, i.e. ~/.ena/CNAG.yaml, with the lines
                                            "username: Webin-XXXX" and "password: ..."
  --center NAME         $WEBIN_CENTER       CNAG
  --umbrella PRJEB...   $ENA_UMBRELLA       PRJEB61747
  --software DIR        $ASSEMBLY_SOFTWARE  /groups/assembly/software
  --java-env ENV        $JAVA_ENV           <software>/conda/JAVA
  --webin-cli JAR       $WEBIN_CLI_JAR      <software>/src/Webin-Cli/webin-cli-11.0.0.jar
"""
import argparse
import csv
import gzip
import os
import re
import shlex
import shutil
import subprocess
import sys
import urllib.parse
import urllib.request

PORTAL = "https://www.ebi.ac.uk/ena/portal/api/search"
FIELDS = ["STUDY", "SAMPLE", "RUN_REF", "ASSEMBLYNAME", "ASSEMBLY_TYPE", "COVERAGE", "PROGRAM",
          "PLATFORM", "MINGAPLENGTH", "MOLECULETYPE", "FASTA", "CHROMOSOME_LIST", "UNLOCALISED_LIST"]
NAME_RE = re.compile(r"^[A-Za-z0-9][A-Za-z0-9_.#-]*$")
SEX = {"X", "Y", "Z", "W"}
GAP_RE = re.compile(rb"[Nn]+")


def die(msg):
    sys.exit("assembly_manifest.py: error: " + msg)


def warn(msg):
    print("WARNING: " + msg, file=sys.stderr)


def open_in(path):
    with open(path, "rb") as f:
        gz = f.read(2) == b"\x1f\x8b"
    return gzip.open(path, "rb") if gz else open(path, "rb")


class GzipOut:
    """A gzip file being written, through pigz when available."""

    def __init__(self, path):
        self.proc = None
        if shutil.which("pigz"):
            self.out = open(path, "wb")
            self.proc = subprocess.Popen(["pigz", "-c", "-3", "-p", "4"], stdin=subprocess.PIPE,
                                         stdout=self.out)
            self.write = self.proc.stdin.write
        else:
            self.out = gzip.open(path, "wb", compresslevel=3)
            self.write = self.out.write

    def close(self):
        if self.proc:
            self.proc.stdin.close()
            if self.proc.wait():
                die("pigz failed")
        self.out.close()


def write_text_gz(path, rows):
    with gzip.open(path, "wt", newline="\n") as f:
        for r in rows:
            f.write("\t".join(r) + "\n")


def copy_fasta(src, out):
    """Copy a FASTA with bare names; return {name: length} and the shortest run of N."""
    lengths, min_gap = {}, None
    name, chunks = None, []

    def finish():
        nonlocal min_gap
        if name is None:
            return
        seq = b"".join(chunks)
        if not seq:
            die("%s: %s is empty" % (src, name))
        lengths[name] = len(seq)
        if seq[:1] in b"Nn" or seq[-1:] in b"Nn":
            warn("%s starts or ends with N, which ENA rejects" % name)
        for m in GAP_RE.finditer(seq):
            n = m.end() - m.start()
            if min_gap is None or n < min_gap:
                min_gap = n

    with open_in(src) as f:
        for line in f:
            line = line.rstrip()
            if line[:1] == b">":
                finish()
                words = line[1:].split()
                if not words:
                    die("%s: header without a name after %s" % (src, name))
                name, chunks = words[0].decode(), []
                if not NAME_RE.match(name):
                    die("%s: clean up the sequence name '%s' first (letters, digits, _ . # -)"
                        % (src, name))
                if name in lengths:
                    die("%s: sequence %s is there twice" % (src, name))
                out.write(b">" + words[0] + b"\n")
            elif line:
                if name is None:
                    die("%s is not a FASTA file" % src)
                chunks.append(line)
                out.write(line + b"\n")
    finish()
    if not lengths:
        die("no sequences in %s" % src)
    return lengths, min_gap


def read_chromosomes(path):
    """Localised and unlocalised (sequence, chromosome) rows of a chromosome.list.csv."""
    placed, unlocs = [], []
    with open(path, newline="") as f:
        for n, row in enumerate(csv.reader(f), 1):
            row = [x.strip() for x in row]
            if not any(row):
                continue
            if len(row) != 3 or row[2] not in ("yes", "no"):
                die("%s line %d: expected sequence,chromosome,yes|no: %s" % (path, n, ",".join(row)))
            name, chrom, localised = row
            if len(name.split()) != 1:
                die("%s line %d: '%s' is not a bare sequence name" % (path, n, name))
            if not NAME_RE.match(chrom) or len(chrom) > 32:
                die("%s line %d: bad chromosome name '%s'" % (path, n, chrom))
            (placed if localised == "yes" else unlocs).append((name, chrom))
    if not placed:
        die("no chromosomes in %s" % path)
    return placed, unlocs


def check_lists(placed, unlocs, lengths):
    listed = [n for n, _ in placed + unlocs]
    for what, names in (("sequence", listed), ("chromosome", [c for _, c in placed])):
        twice = sorted({n for n in names if names.count(n) > 1})
        if twice:
            die("%s listed more than once: %s" % (what, ", ".join(twice)))
    missing = [n for n in listed if n not in lengths]
    if missing:
        die("in the chromosome list but not in the FASTA: " + ", ".join(missing[:10]))
    orphans = sorted({c for _, c in unlocs} - {c for _, c in placed})
    if orphans:
        die("unlocalised sequences of chromosomes that are not in the list: " + ", ".join(orphans))
    forgotten = [n for n in lengths if n not in set(listed) and n.startswith("SUPER")]
    if forgotten:
        warn("named SUPER but not in the chromosome list, so unplaced: " + ", ".join(forgotten[:10]))


def long_read_yield(path, hifi):
    """Sum of the yield column over the long-read rows of an ERGA-submission runs table."""
    total, n = 0, 0
    with open(path, newline="") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            instrument = (r.get("instrument") or "").lower()
            is_long = (re.search("sequel|revio|pacbio", instrument) if hifi
                       else re.search("ion|ont|nanopore", instrument) and "illumina" not in instrument)
            if not is_long:
                continue
            try:
                y = float(r.get("yield") or "")
            except ValueError:
                die("%s: no yield for %s; fill it in or give --cov" % (path, r.get("forward_file_name")))
            print("long reads: %s  %.2f Gb" % (r.get("forward_file_name"), y / 1e9), file=sys.stderr)
            total += y
            n += 1
    if not n:
        die("no %s rows in %s" % ("PacBio" if hifi else "Nanopore", path))
    return total


def portal(result, project, fields):
    q = urllib.parse.urlencode({"result": result, "query": "study_tree(%s)" % project,
                                "fields": fields, "limit": 0, "format": "tsv"})
    with urllib.request.urlopen(PORTAL + "?" + q, timeout=120) as r:
        return list(csv.DictReader(r.read().decode().splitlines(), delimiter="\t"))


def find_study(umbrella, species, word, name):
    """The one public study under the umbrella with this species and word in its title."""
    hap = re.search(r"hap\d+", name)
    hits = []
    for r in portal("study", umbrella, "study_accession,study_title"):
        title = r["study_title"]
        if (species in title and word in title and "alternate" not in title
                and "sequencing and assembly" not in title       # species umbrellas
                and (word != "assembly" or not hap or hap.group() in title)):
            hits.append((r["study_accession"], title))
    if len(hits) != 1:
        die("%d public '%s' studies for '%s' under %s%s; give --project and --runs (private "
            "studies cannot be found)" % (len(hits), word, species, umbrella,
                                          "".join("\n  %s %s" % h for h in hits)))
    return hits[0][0]


def webin_user(conf):
    try:
        with open(conf) as f:
            c = dict(re.findall(r"^(username|password):\s*(\S+)", f.read(), re.M))
    except OSError:
        c = {}
    return c["username"] if len(c) == 2 else None


def parse_args():
    env = os.environ.get
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)

    def opt(*names, **kw):
        ap.add_argument(*[d + n for n in names for d in (("-", "--") if len(n) > 1 else ("-",))], **kw)

    opt("name", required=True, help="assembly name, e.g. mHomSap1.1; also the output prefix")
    opt("assembly", "fasta", "fa", "f", required=True, help="nuclear assembly FASTA, plain or gzipped")
    opt("chr", help="chromosome.list.csv from pretext-to-asm")
    opt("mito", "MT", "mt", "m", help="mitogenome FASTA with one circular sequence (hap1 only)")
    opt("cov", type=float, help="long-read coverage")
    opt("runs-table", help="instead of --cov: ERGA-submission runs table; coverage = "
                           "sum of the long-read yields / genome length")
    opt("genome-length", type=int, help="length for --runs-table, e.g. hap1's when preparing "
                                        "hap2 (default: this FASTA without the mitogenome)")
    opt("sample", required=True, help="BioSample accession of the long reads")
    opt("project", help="assembly study (default: looked up by species under the umbrella)")
    opt("runs", help="long-read runs, comma-separated (default: looked up by species)")
    opt("species", help='"Genus species", for the lookups')
    opt("hifi", "pb", "pacbio", action="store_true", help="PacBio HiFi reads (default: Nanopore)")
    opt("assembler", default="HIFIASM, YAHS", help="default: %(default)s")
    opt("hic", default="Omni-C", help="Hi-C protocol (default: %(default)s)")
    opt("outdir", "o", default=".", help="default: current directory")
    opt("webin", default=env("WEBIN_ACCOUNT", "CNAG"))
    opt("center", default=env("WEBIN_CENTER", "CNAG"))
    opt("umbrella", default=env("ENA_UMBRELLA", "PRJEB61747"))
    opt("software", default=env("ASSEMBLY_SOFTWARE", "/groups/assembly/software"))
    opt("java-env", default=env("JAVA_ENV"))
    opt("webin-cli", default=env("WEBIN_CLI_JAR"))
    a = ap.parse_args()
    if (a.cov is None) == (a.runs_table is None):
        ap.error("give one of --cov and --runs-table")
    if not (a.project and a.runs) and not a.species:
        ap.error("--species is needed to look up the study or the runs")
    if a.mito and not a.chr:
        ap.error("--mito needs --chr: the mitogenome is submitted through the chromosome list")
    if not NAME_RE.match(a.name):
        ap.error("bad assembly name '%s'" % a.name)
    for p in (a.assembly, a.chr, a.mito, a.runs_table):
        if p and not os.path.isfile(p):
            ap.error("%s does not exist" % p)
    a.software = a.software.rstrip("/")
    a.java_env = a.java_env or a.software + "/conda/JAVA"
    a.webin_cli = a.webin_cli or a.software + "/src/Webin-Cli/webin-cli-11.0.0.jar"
    return a


def main():
    a = parse_args()
    os.makedirs(a.outdir, exist_ok=True)

    def path(suffix):
        return os.path.join(a.outdir, a.name + suffix)

    fasta, manifest = path(".asm.fa.gz"), path(".assembly_manifest.txt")
    for p in (a.assembly, a.mito):
        if p and os.path.exists(fasta) and os.path.samefile(p, fasta):
            die("%s is the output file; rename the input" % p)

    placed, unlocs = read_chromosomes(a.chr) if a.chr else ([], [])
    hap2 = re.search(r"hap[2-9]", a.name)
    if hap2 and a.mito:
        die("the mitogenome goes into hap1, not %s" % hap2.group())
    sex = sorted(SEX & {c for _, c in placed})
    if hap2 and {"W", "Y"} & set(sex):
        die("%s in %s; the sex chromosomes of a ZW or XY animal go into hap1"
            % (" and ".join(sex), hap2.group()))
    if hap2 and sex:
        warn("%s in %s: right only for a ZZ or XX animal; otherwise it goes into hap1"
             % (sex[0], hap2.group()))

    m = {"ASSEMBLYNAME": a.name, "ASSEMBLY_TYPE": "isolate", "MOLECULETYPE": "genomic DNA",
         "SAMPLE": a.sample, "PROGRAM": a.assembler.upper(),
         "PLATFORM": ("PacBio HiFi, " if a.hifi else "ONT, Illumina, ") + a.hic}
    m["STUDY"] = a.project or find_study(a.umbrella, a.species, "assembly", a.name)
    if a.runs:
        m["RUN_REF"] = ",".join(a.runs.replace(",", " ").split())
    else:
        data = find_study(a.umbrella, a.species, "data", a.name)
        platform = "PACBIO_SMRT" if a.hifi else "OXFORD_NANOPORE"
        m["RUN_REF"] = ",".join(r["run_accession"] for r in portal(
            "read_run", data, "run_accession,instrument_platform")
            if r["instrument_platform"] == platform)
        if not m["RUN_REF"]:
            die("no %s runs in %s" % (platform, data))

    out = GzipOut(fasta)
    lengths, min_gap = copy_fasta(a.assembly, out)
    nuclear = sum(lengths.values())
    chrom_rows = [(n, c, "Linear-Chromosome") for n, c in placed]
    if a.mito:
        mito, _ = copy_fasta(a.mito, out)
        if len(mito) != 1:
            die("%s has %d sequences, expected one" % (a.mito, len(mito)))
        mt = next(iter(mito))
        if mt in lengths or any(c == "MT" for _, c in placed):
            die("the assembly already has a mitogenome or a sequence called " + mt)
        lengths.update(mito)
        chrom_rows.append((mt, "MT", "Circular-Chromosome", "Mitochondrion"))
    out.close()
    m["FASTA"] = os.path.basename(fasta)
    if min_gap:
        m["MINGAPLENGTH"] = str(min_gap)
    if placed:
        check_lists(placed, unlocs, lengths)
        write_text_gz(path(".chromosome.list.txt.gz"), chrom_rows)
        m["CHROMOSOME_LIST"] = a.name + ".chromosome.list.txt.gz"
    if unlocs:
        write_text_gz(path(".unlocalized.txt.gz"), unlocs)
        m["UNLOCALISED_LIST"] = a.name + ".unlocalized.txt.gz"

    cov = a.cov
    if cov is None:
        cov = long_read_yield(a.runs_table, a.hifi) / (a.genome_length or nuclear)
    m["COVERAGE"] = "%d" % round(cov)

    with open(manifest, "w") as f:
        for k in FIELDS:
            if m.get(k):
                f.write("%s\t%s\n" % (k, m[k]))
    print("%s: %d sequences, nuclear %d bp; %d chromosomes%s, %d unlocalised, %d unplaced" % (
        a.name, len(lengths), nuclear, len(placed), " + MT" if a.mito else "", len(unlocs),
        len(lengths) - len(chrom_rows) - len(unlocs)), file=sys.stderr)
    with open(manifest) as f:
        sys.stderr.write(f.read())

    # The password is never printed: the command reads it from the credentials file when it runs.
    conf = a.webin if "/" in a.webin or re.search(r"\.ya?ml$", a.webin) \
        else os.path.expanduser("~/.ena/%s.yaml" % a.webin)
    user = webin_user(conf)
    if not user:
        warn("no username and password in %s; create it before submitting" % conf)
    if not os.path.exists(a.webin_cli):
        warn("%s not found; set --webin-cli or $WEBIN_CLI_JAR" % a.webin_cli)
    print("Check %s, then run in its folder (-validate first, then -submit):" % manifest)
    print("conda activate %s\nmkdir -p submit" % shlex.quote(a.java_env))
    for action in ("-validate", "-submit"):
        print("WEBIN_PASSWORD=\"$(awk '$1==\"password:\"{print $2}' %s)\" java -jar %s -context genome "
              "-userName %s -passwordEnv WEBIN_PASSWORD -manifest %s -centerName %s -outputDir submit %s"
              % (shlex.quote(conf), shlex.quote(a.webin_cli), user or "Webin-XXXX",
                 os.path.basename(manifest), shlex.quote(a.center), action))


if __name__ == "__main__":
    main()
