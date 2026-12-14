#!/usr/bin/env python3
"""
gff3_to_ena.py - turn a CNAG annotation GFF3 into an ENA-compliant GFF3 for a
DECOUPLED_ANNOTATION submission with webin-cli (-context annotation).

ENA spec: https://ena-docs.readthedocs.io/en/latest/submit/gff3.html

What it does
  1. Maps the annotated assembly's sequence names (SUPER_1, scaffold_25, ...) to
     the INSDC accessions of the GCA (OZ596658.1, CGWZYJ010000001.1, ...).
     Matching is by sequence MD5 first, then by name (SUPER_N <-> "chromosome: N",
     scaffold_X <-> "contig: scaffold_X") and always checks the lengths.
  2. Fixes GFF3 formatting: empty attributes (";;"), unencoded ';' and ','
     inside values (e.g. Ontology_term=GO:1;GO:2), non-ASCII characters,
     reserved characters, "transcript" -> mRNA (lnc_RNA if it has no CDS),
     "###" directives, feature ordering (parents before children, by start).
  3. Rewrites locus tags: <in_prefix>009488 -> <LOCUS_TAG_PREFIX>_009488 in
     every ID/Parent, and adds locus_tag=<prefix>_<number> to the gene and all
     of its components.
  4. Keeps only attributes ENA understands: ID, Parent, locus_tag, product,
     transl_table, partial, note, and Dbxref=GO:... on CDSs (with --keep-go).
     The CDS product comes from the transcript's Description (or --products
     file, or "hypothetical protein").
  5. Translates every CDS from the GCA sequence and compares it with the
     peptide FASTA (if given): reports internal stops, missing start/stop
     codons (-> partial=start / partial=end) and mismatches.
  6. Adds ##gff-version, ##species and ##sequence-region pragmas and, by
     default, a ##FASTA section with the protein sequences (ID = CDS ID).
  7. Validates the result offline with ENA's gff3tools validator bundled in
     webin-cli (and, if Webin credentials are available, with
     `webin-cli -validate`), writes the webin-cli manifest and prints the
     submission command to STDERR. It never submits.

  Offline validation uses gff3tools from inside the webin-cli jar:
    java -Dloader.main=uk.ac.ebi.embl.gff3tools.cli.Main -cp webin-cli.jar \\
         org.springframework.boot.loader.PropertiesLauncher validation|translate ...
  Known gff3tools 5.5.1 quirks (reported, not treated as errors): "validation"
  does not compare the ##FASTA peptides with the CDS; "translate" ignores the
  phase of the 5'-most CDS segment and shows a 5'-partial CDS's first codon as Met.

webin-cli jar: --webin-cli PATH, or $WEBIN_CLI_JAR, or the default below.
  https://github.com/enasequence/webin-cli/releases/tag/11.0.0

Requirements: Python >= 3.8 (stdlib only), Java >= 17 for validation.

Example
  export WEBIN_CLI_JAR=~/opt/webin-cli/webin-cli-11.0.0.jar
  gff3_to_ena.py --gff SARD1A.FA.gff3.gz --study PRJEB132164 \\
      --assembly GCA_990211907.1 --gca-fasta GCA_990211907.1.fasta \\
      --annotated-fasta fSarSar1.1.primary.curated.fa.gz \\
      --pep SARD1A.pep.fa --locus-tag-prefix SARD1A --outdir ena_gff3
"""

import argparse
import gzip
import hashlib
import os
import re
import shutil
import subprocess
import sys
import unicodedata
import urllib.request
from collections import OrderedDict, defaultdict

DEFAULT_WEBIN_CLI = os.path.expanduser("~/opt/webin-cli/webin-cli-11.0.0.jar")
GFF3TOOLS_MAIN = "uk.ac.ebi.embl.gff3tools.cli.Main"
SPRING_LAUNCHER = "org.springframework.boot.loader.PropertiesLauncher"


# --------------------------------------------------------------------------- utils
def log(msg):
    print(msg, file=sys.stderr, flush=True)


def die(msg):
    log("ERROR: " + msg)
    sys.exit(1)


def xopen(path, mode="rt"):
    with open(path, "rb") as fh:
        magic = fh.read(2)
    if magic == b"\x1f\x8b":
        return gzip.open(path, mode)
    return open(path, mode)


def read_fasta(path):
    """Yield (header_without_>, sequence_bytes_upper)."""
    header, chunks = None, []
    with xopen(path, "rb") as fh:
        for line in fh:
            if line.startswith(b">"):
                if header is not None:
                    yield header, b"".join(chunks).upper()
                header = line[1:].strip().decode()
                chunks = []
            else:
                chunks.append(line.strip())
    if header is not None:
        yield header, b"".join(chunks).upper()


# ------------------------------------------------------------ genetic code tables
BASES = "TCAG"
CODES = {
    1: "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
    2: "FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIMMTTTTNNKKSS**VVVVAAAADDEEGGGG",
}
STARTS = {1: {"ATG"}, 2: {"ATG", "ATA", "ATT", "ATC", "GTG"}}


def codon_table(tt):
    aa = CODES[tt]
    t, i = {}, 0
    for a in BASES:
        for b in BASES:
            for c in BASES:
                t[a + b + c] = aa[i]
                i += 1
    return t


TABLES = {k: codon_table(k) for k in CODES}
COMP = bytes.maketrans(b"ACGTNRYKMSWBDHV", b"TGCANYRMKSWVHDB")


def revcomp(s):
    return s.translate(COMP)[::-1]


def translate(nt, tt, partial_end=False):
    """Conceptual translation. Like ENA, an incomplete final codon of a 3'-partial
    CDS is translated when all its completions give the same amino acid."""
    tab = TABLES[tt]
    prot = "".join(tab.get(nt[i:i + 3], "X") for i in range(0, len(nt) - 2, 3))
    rem = len(nt) % 3
    if partial_end and rem:
        frag = nt[-rem:]
        aas = {tab.get(frag + x, "X") for x in
               (["A", "C", "G", "T"] if rem == 2 else
                [a + b for a in "ACGT" for b in "ACGT"])}
        if len(aas) == 1 and "X" not in aas and "*" not in aas:
            prot += aas.pop()
    return prot


# ------------------------------------------------------------- attribute handling
ENC = {"%": "%25", ";": "%3B", "=": "%3D", "&": "%26", ",": "%2C",
       "\t": "%09", "\n": "%0A", "\r": "%0D"}


def to_ascii(s):
    s = unicodedata.normalize("NFKD", s)
    return s.encode("ascii", "ignore").decode()


def enc(v):
    v = to_ascii(v)
    return "".join(ENC.get(c, c) for c in v)


def parse_attrs(col9):
    """Tolerant parser. Fragments without '=' (e.g. the 'GO:2' in
    'Ontology_term=GO:1;GO:2') are appended to the previous attribute as
    extra values. Empty fragments (';;') are dropped. Values are URL-decoded."""
    attrs = OrderedDict()
    last = None
    for frag in col9.strip().split(";"):
        frag = frag.strip()
        if not frag:
            continue
        if "=" in frag:
            k, v = frag.split("=", 1)
            k = k.strip()
            vals = [urllib.request.unquote(x) for x in v.split(",") if x != ""]
            attrs.setdefault(k, []).extend(vals)
            last = k
        elif last is not None:
            attrs[last].append(urllib.request.unquote(frag))
        else:
            attrs.setdefault("Note", []).append(urllib.request.unquote(frag))
    return attrs


def fmt_attrs(attrs):
    out = []
    for k, vals in attrs.items():
        if vals is None or vals == []:
            continue
        if isinstance(vals, str):
            vals = [vals]
        out.append("%s=%s" % (k, ",".join(enc(str(v)) for v in vals)))
    return ";".join(out)


def clean_product(p):
    if not p:
        return None
    p = to_ascii(p).strip().rstrip(";").strip()
    p = re.sub(r"\s*\((Fragment|Fragments)\)\s*$", "", p, flags=re.I)
    p = re.sub(r"\s+", " ", p)
    if not p or p.lower() in ("na", "none", "unknown", "-"):
        return None
    return p


# ------------------------------------------------------------- sequence matching
def parse_insdc_header(h):
    """'ENA|OZ596658|OZ596658.1 Sarda sarda ..., chromosome: 1' ->
    ('OZ596658.1', 'Sarda sarda ..., chromosome: 1')"""
    tok, _, desc = h.partition(" ")
    if "|" in tok:
        parts = [p for p in tok.split("|") if p]
        acc = next((p for p in reversed(parts) if re.search(r"\.\d+$", p)), parts[-1])
    else:
        acc = tok
    return acc, desc


def insdc_name_keys(desc):
    """Names under which an INSDC sequence could appear in the annotated FASTA."""
    keys = set()
    m = re.search(r"(chromosome|linkage group|contig|scaffold|organelle|plasmid)\s*:\s*(\S+)",
                  desc, re.I)
    if m:
        kind, val = m.group(1).lower(), m.group(2).rstrip(",")
        keys.add(val)
        if kind == "chromosome":
            for pfx in ("SUPER_", "SUPER", "chr", "Chr", "chromosome_", "LG"):
                keys.add(pfx + val)
        if kind == "organelle" and val.lower().startswith("mitochond"):
            keys.update({"MT", "mito", "chrM", "SUPER_MT", "mitochondrion"})
    return keys


def match_sequences(gca_fa, ann_fa, used_names):
    """Returns (mapping name->acc, gca_info acc->dict, gca_seqs acc->bytes)."""
    log("Reading GCA FASTA %s" % gca_fa)
    gca, gca_seqs = OrderedDict(), {}
    for h, s in read_fasta(gca_fa):
        acc, desc = parse_insdc_header(h)
        gca[acc] = {"len": len(s), "md5": hashlib.md5(s).hexdigest(), "desc": desc,
                    "keys": insdc_name_keys(desc)}
        gca_seqs[acc] = s
    log("  %d sequences" % len(gca))

    log("Reading annotated FASTA %s" % ann_fa)
    ann = OrderedDict()
    for h, s in read_fasta(ann_fa):
        ann[h.split()[0]] = {"len": len(s), "md5": hashlib.md5(s).hexdigest()}
    log("  %d sequences" % len(ann))

    by_md5 = defaultdict(list)
    for acc, d in gca.items():
        by_md5[d["md5"]].append(acc)
    by_key = defaultdict(list)
    for acc, d in gca.items():
        for k in d["keys"]:
            by_key[k].append(acc)
    by_len = defaultdict(list)
    for acc, d in gca.items():
        by_len[d["len"]].append(acc)

    mapping, how, taken = {}, {}, set()
    # pass 1: identical sequence (unique MD5), confirmed by name when possible
    for name, d in ann.items():
        c = [a for a in by_md5.get(d["md5"], []) if a not in taken]
        if len(c) > 1:
            named = [a for a in c if name in gca[a]["keys"]]
            c = named if len(named) == 1 else c
        if len(c) == 1:
            mapping[name], how[name] = c[0], "md5" + ("+name" if name in gca[c[0]]["keys"] else "")
            taken.add(c[0])
    # pass 2: name + length (sequence differs, e.g. soft-masking was not the issue)
    for name, d in ann.items():
        if name in mapping:
            continue
        c = [a for a in by_key.get(name, []) if a not in taken and gca[a]["len"] == d["len"]]
        if len(c) == 1:
            mapping[name], how[name] = c[0], "name+length (SEQUENCE DIFFERS)"
            taken.add(c[0])
    # pass 3: unique length
    for name, d in ann.items():
        if name in mapping:
            continue
        c = [a for a in by_len.get(d["len"], []) if a not in taken]
        if len(c) == 1:
            mapping[name], how[name] = c[0], "length only (SEQUENCE DIFFERS)"
            taken.add(c[0])

    missing = [n for n in used_names if n not in mapping]
    if missing:
        die("could not map annotated sequences used in the GFF to the GCA: %s" %
            ", ".join(missing[:20]))
    differs = [n for n in used_names if "DIFFERS" in how[n]]
    unmatched_gca = [a for a in gca if a not in taken]
    return mapping, how, gca, gca_seqs, ann, differs, unmatched_gca


# ------------------------------------------------------------------ GFF reading
class Feat:
    __slots__ = ("seqid", "source", "type", "start", "end", "score", "strand",
                 "phase", "attrs", "lineno")

    def __init__(self, cols, lineno):
        (self.seqid, self.source, self.type, s, e, self.score, self.strand,
         self.phase, col9) = cols
        self.start, self.end = int(s), int(e)
        if self.start > self.end:
            self.start, self.end = self.end, self.start
        self.attrs = parse_attrs(col9)
        self.lineno = lineno

    def a(self, k):
        v = self.attrs.get(k)
        return v[0] if v else None


def read_gff(path):
    feats, fasta_seen = [], False
    with xopen(path, "rt") as fh:
        for n, line in enumerate(fh, 1):
            line = line.rstrip("\n\r")
            if not line.strip():
                continue
            if line.startswith("##FASTA"):
                fasta_seen = True
                break
            if line.startswith("#"):
                continue
            cols = line.split("\t")
            if len(cols) != 9:
                cols = re.split(r"\s+", line, maxsplit=8)
                if len(cols) != 9:
                    log("WARNING: line %d has %d columns, skipped" % (n, len(cols)))
                    continue
            feats.append(Feat(cols, n))
    if fasta_seen:
        log("NOTE: input ##FASTA section ignored")
    return feats


def lookup_taxid(assembly):
    """Taxon id of an assembly from the ENA browser API (urllib, then curl)."""
    url = "https://www.ebi.ac.uk/ena/browser/api/xml/%s" % assembly
    for attempt in range(3):
        xml = ""
        try:
            with urllib.request.urlopen(url, timeout=60) as r:
                xml = r.read().decode()
        except Exception:
            try:
                xml = subprocess.run(["curl", "-sfL", "--max-time", "90", url],
                                     stdout=subprocess.PIPE, text=True).stdout
            except Exception:
                pass
        m = re.search(r"<TAXON_ID>(\d+)</TAXON_ID>", xml)
        if m:
            log("Taxon id %s (from ENA %s)" % (m.group(1), assembly))
            return m.group(1)
        log("NOTE: ENA taxon lookup attempt %d failed" % (attempt + 1))
    return None


# ---------------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--gff", required=True, help="input annotation GFF3 (.gz ok)")
    ap.add_argument("--study", required=True, help="annotation study accession (PRJEB...)")
    ap.add_argument("--assembly", required=True,
                    help="versioned GCA accession annotated (manifest PRIMARY_ID)")
    ap.add_argument("--gca-fasta", required=True,
                    help="FASTA of the GCA as downloaded from ENA (.gz ok)")
    ap.add_argument("--annotated-fasta", required=True,
                    help="FASTA the annotation was made on (.gz ok)")
    ap.add_argument("--pep", help="peptide FASTA of the annotation, to check translations")
    ap.add_argument("--locus-tag-prefix", required=True,
                    help="registered locus tag prefix to use in the output (e.g. SARD1A)")
    ap.add_argument("--input-prefix",
                    help="prefix used in the input IDs (default: guessed from gene IDs)")
    ap.add_argument("--products", help="optional TSV protein_id<TAB>product name, used "
                    "when a transcript has no Description (e.g. protein_definitions.txt)")
    ap.add_argument("--taxid", help="NCBI taxon id (default: looked up at ENA from --assembly)")
    ap.add_argument("--name", help="manifest NAME (default: <prefix>_<assembly>_annotation)")
    ap.add_argument("--description", help="manifest DESCRIPTION")
    ap.add_argument("--outdir", default=".", help="output directory (default .)")
    ap.add_argument("--out-prefix", help="output file prefix (default <locus_tag_prefix>.ena)")
    ap.add_argument("--transl-table", type=int, default=1,
                    help="nuclear genetic code (default 1)")
    ap.add_argument("--mito-transl-table", type=int, default=2,
                    help="genetic code for sequences described as mitochondrion (default 2)")
    ap.add_argument("--no-protein-fasta", action="store_true",
                    help="do not add the ##FASTA section with protein sequences")
    ap.add_argument("--keep-go", action="store_true",
                    help="write the transcripts' GO terms (Ontology_term) as Dbxref=GO:nnnnnnn "
                    "on their CDS (INSDC /db_xref)")
    ap.add_argument("--keep-source", action="store_true",
                    help="keep column 2 (default: '.')")
    ap.add_argument("--webin-cli", default=os.environ.get("WEBIN_CLI_JAR", DEFAULT_WEBIN_CLI),
                    help="webin-cli jar (default $WEBIN_CLI_JAR or %s)" % DEFAULT_WEBIN_CLI)
    ap.add_argument("--webin-user", default=os.environ.get("WEBIN_USERNAME"),
                    help="Webin user; with $WEBIN_PASSWORD set, also runs webin-cli -validate")
    ap.add_argument("--skip-validation", action="store_true")
    ap.add_argument("--keep-tmp", action="store_true", help="keep the validation FASTA")
    args = ap.parse_args()

    out_tag = args.locus_tag_prefix
    if not re.fullmatch(r"[A-Z][A-Z0-9]{2,11}", out_tag):
        die("locus tag prefix must be 3-12 upper-case alphanumerics starting with a letter")
    if not re.fullmatch(r"GCA_\d+\.\d+", args.assembly):
        log("WARNING: --assembly %s does not look like a versioned GCA accession" % args.assembly)
    os.makedirs(args.outdir, exist_ok=True)
    out_prefix = args.out_prefix or "%s.ena" % out_tag
    name = args.name or "%s_%s_annotation" % (out_tag, args.assembly)

    # ---------------------------------------------------------------- read GFF
    log("Reading GFF %s" % args.gff)
    feats = read_gff(args.gff)
    log("  %d features" % len(feats))

    genes = [f for f in feats if f.type == "gene" or f.type.endswith("gene")]
    in_prefix = args.input_prefix
    if not in_prefix:
        cnt = defaultdict(int)
        for g in genes:
            m = re.match(r"^([A-Za-z][A-Za-z0-9]*?)_?(\d+)$", g.a("ID") or "")
            if m:
                cnt[m.group(1)] += 1
        if not cnt:
            die("cannot guess input locus tag prefix; use --input-prefix")
        in_prefix = max(cnt, key=cnt.get)
    log("Locus tags: %s<digits> -> %s_<digits>" % (in_prefix, out_tag))
    id_re = re.compile(r"^%s_?(\d+)(.*)$" % re.escape(in_prefix))

    def rename(x):
        m = id_re.match(x)
        return "%s_%s%s" % (out_tag, m.group(1), m.group(2)) if m else x

    # -------------------------------------------------------- sequence mapping
    used = list(OrderedDict.fromkeys(f.seqid for f in feats))
    mapping, how, gca, gca_seqs, ann, differs, unmatched_gca = match_sequences(
        args.gca_fasta, args.annotated_fasta, used)
    map_tsv = os.path.join(args.outdir, out_prefix + ".seqmap.tsv")
    with open(map_tsv, "w") as fh:
        fh.write("annotated_name\tlength\tinsdc_accession\tinsdc_length\tmatched_by\tused_in_gff\tinsdc_description\n")
        for n, d in ann.items():
            a = mapping.get(n, "")
            fh.write("%s\t%d\t%s\t%s\t%s\t%s\t%s\n" % (
                n, d["len"], a, gca[a]["len"] if a else "", how.get(n, "UNMATCHED"),
                "yes" if n in used else "no", gca[a]["desc"] if a else ""))
    log("  mapped %d/%d annotated sequences (%d used in GFF); map in %s" %
        (len(mapping), len(ann), len(used), map_tsv))
    if unmatched_gca:
        log("  GCA sequences with no annotated counterpart (fine, e.g. mito): %s" %
            ", ".join("%s (%s)" % (a, gca[a]["desc"]) for a in unmatched_gca[:10]))
    if differs:
        log("WARNING: sequence content differs for %d sequences (matched by name/length "
            "only): %s. Check the translation report." % (len(differs), ", ".join(differs)))

    # --------------------------------------------------------------- products
    prod_file = {}
    if args.products:
        with xopen(args.products) as fh:
            for line in fh:
                p = line.rstrip("\n").split("\t")
                if len(p) >= 2:
                    prod_file[p[0]] = p[1]

    # -------------------------------------------------------- build hierarchy
    by_id = {}
    children = defaultdict(list)
    for f in feats:
        fid = f.a("ID")
        if fid and fid not in by_id:
            by_id[fid] = f
        for p in f.attrs.get("Parent", []):
            children[p].append(f)

    def parent_chain_gene(f):
        seen = 0
        while f.attrs.get("Parent") and seen < 10:
            f = by_id.get(f.attrs["Parent"][0])
            if f is None:
                return None
            seen += 1
        return f

    # ---------------------------------------------------- per transcript CDS
    tx_cds = defaultdict(list)
    for f in feats:
        if f.type == "CDS":
            for p in f.attrs.get("Parent", []):
                tx_cds[p].append(f)

    # ---------------------------------------------------------- peptides
    pep = {}
    if args.pep:
        for h, s in read_fasta(args.pep):
            pep[h.split()[0]] = s.decode().rstrip("*")
        log("Read %d peptides from %s" % (len(pep), args.pep))

    # ------------------------------------------------------- translate CDS
    log("Translating CDSs")
    stats = defaultdict(int)
    cds_info = {}  # original CDS ID -> dict(partial, protein, tt, product)
    tr_rows = []
    for tid, cds in tx_cds.items():
        t = by_id.get(tid)
        cid = cds[0].a("ID") or (tid + ".cds")
        seqid = cds[0].seqid
        acc = mapping[seqid]
        tt = args.mito_transl_table if "mitochond" in gca[acc]["desc"].lower() else args.transl_table
        strand = cds[0].strand
        segs = sorted(cds, key=lambda f: f.start, reverse=(strand == "-"))
        s = gca_seqs[acc]
        nt = b"".join(s[f.start - 1:f.end] for f in sorted(segs, key=lambda f: f.start))
        if strand == "-":
            nt = revcomp(nt)
        ph = segs[0].phase
        ph = int(ph) if ph in ("0", "1", "2") else 0
        nt = nt[ph:].decode()
        prot = translate(nt, tt)
        has_stop = prot.endswith("*")
        if not has_stop:
            prot = translate(nt, tt, partial_end=True)
        core = prot[:-1] if has_stop else prot
        internal = core.count("*")
        has_start = ph == 0 and nt[:3] in STARTS[tt]
        flags_in = set()
        for f in cds:
            if (f.a("5_prime_partial") or "").lower() == "true":
                flags_in.add("start")
            if (f.a("3_prime_partial") or "").lower() == "true":
                flags_in.add("end")
        partial = set(flags_in)
        if not has_start:
            partial.add("start")
        if not has_stop:
            partial.add("end")
        if has_start and "start" not in partial and core:
            core = "M" + core[1:]  # alternative start codons translate as Met
        # product
        product = None
        pid = t.a("product") if t is not None else None
        if t is not None:
            product = clean_product(t.a("Description"))
        if not product and pid and pid in prod_file:
            product = clean_product(prod_file[pid])
        if not product:
            product = "hypothetical protein"
            stats["product_hypothetical"] += 1
        # compare with peptide
        cmp = "no_pep"
        if pep:
            ref = pep.get(pid) if pid else None
            if ref is None:
                ref = pep.get(tid) or pep.get(cid)
            if ref is None:
                cmp = "pep_missing"
            elif ref == core:
                cmp = "identical"
            elif "end" in partial and ref[:len(core)] == core and len(ref) == len(core) + 1:
                # pep translated the incomplete last codon of a 3'-partial CDS
                cmp = "identical_except_partial_last_codon"
            elif ref.replace("X", "") and len(ref) == len(core) and sum(
                    a != b for a, b in zip(ref, core)) <= max(1, len(core) // 100):
                cmp = "near_identical"
            else:
                cmp = "DIFFERENT"
        stats["cds"] += 1
        stats["cmp_" + cmp] += 1
        if internal:
            stats["internal_stop"] += 1
        if "start" in partial:
            stats["partial_start"] += 1
        if "end" in partial:
            stats["partial_end"] += 1
        if len(nt) % 3:
            stats["len_not_mult3"] += 1
        cds_info[cid] = {"partial": partial, "protein": core, "tt": tt,
                         "phase5": ph,
                         "first": (segs[0].start, segs[0].end),
                         "last": (segs[-1].start, segs[-1].end),
                         "product": product, "internal": internal}
        tr_rows.append((tid, cid, pid or "", seqid, acc, strand, len(nt), len(core),
                        "yes" if has_start else "no", "yes" if has_stop else "no",
                        internal, ",".join(sorted(partial)) or "-", cmp))
    tr_tsv = os.path.join(args.outdir, out_prefix + ".translation_check.tsv")
    with open(tr_tsv, "w") as fh:
        fh.write("transcript\tcds_id\tprotein_id\tseqid\taccession\tstrand\tcds_nt\tprot_aa"
                 "\tstart_codon\tstop_codon\tinternal_stops\tpartial\tvs_pep\n")
        for r in tr_rows:
            fh.write("\t".join(map(str, r)) + "\n")
    log("  CDS: %d | identical to pep: %d | identical except incomplete last codon: %d | "
        "near-identical: %d | DIFFERENT: %d | "
        "pep missing: %d | internal stops: %d | partial start: %d | partial end: %d | "
        "length not multiple of 3: %d | hypothetical product: %d" % (
            stats["cds"], stats["cmp_identical"],
            stats["cmp_identical_except_partial_last_codon"], stats["cmp_near_identical"],
            stats["cmp_DIFFERENT"], stats["cmp_pep_missing"], stats["internal_stop"],
            stats["partial_start"], stats["partial_end"], stats["len_not_mult3"],
            stats["product_hypothetical"]))
    log("  per-CDS report: %s" % tr_tsv)
    if stats["internal_stop"]:
        log("WARNING: %d CDSs have internal stop codons; ENA will reject them unless "
            "fixed or marked pseudo" % stats["internal_stop"])

    # ------------------------------------------------------- build output rows
    log("Writing ENA GFF3")
    seq_order = {a: i for i, a in enumerate(gca)}
    type_order = {"gene": 0, "mRNA": 1, "lnc_RNA": 1, "ncRNA": 1, "exon": 2,
                  "five_prime_UTR": 3, "CDS": 4, "three_prime_UTR": 5}

    def out_type(f):
        if f.type in ("transcript", "mRNA"):
            return "mRNA" if f.a("ID") in tx_cds else "lnc_RNA"
        return f.type

    rows = []
    n_go = 0
    for f in feats:
        acc = mapping[f.seqid]
        if f.end > gca[acc]["len"]:
            die("feature at line %d ends beyond %s (%d > %d)" %
                (f.lineno, f.seqid, f.end, gca[acc]["len"]))
        g = parent_chain_gene(f)
        if g is None:
            die("feature at line %d has a Parent that does not exist" % f.lineno)
        gm = id_re.match(g.a("ID") or "")
        if not gm:
            die("gene ID %s at line %d does not match prefix %s" %
                (g.a("ID"), g.lineno, in_prefix))
        locus = "%s_%s" % (out_tag, gm.group(1))
        typ = out_type(f)
        a = OrderedDict()
        if f.a("ID"):
            a["ID"] = rename(f.a("ID"))
        if f.attrs.get("Parent"):
            a["Parent"] = [rename(p) for p in f.attrs["Parent"]]
        a["locus_tag"] = locus
        phase = "."
        if typ == "CDS":
            ci = cds_info.get(f.a("ID") or (f.a("Parent") + ".cds"))
            if ci is None:
                die("internal: CDS at line %d not translated" % f.lineno)
            if not a.get("ID"):
                a["ID"] = rename(f.a("Parent") + ".cds")
            a["product"] = ci["product"]
            a["transl_table"] = str(ci["tt"])
            # partial goes only on the segment(s) where the join opens/closes:
            # 5'-most segment carries "start", 3'-most carries "end"
            seg_p = [p for p in ("start", "end") if p in ci["partial"] and
                     (f.start, f.end) == ci["first" if p == "start" else "last"]]
            if seg_p:
                a["partial"] = seg_p  # list -> "start,end" with a literal comma
            if args.keep_go:
                # GO terms of the transcript as INSDC db_xref on every CDS row
                tx = by_id.get(f.a("Parent") or "")
                go = list(OrderedDict.fromkeys(
                    x for x in (tx.attrs.get("Ontology_term", []) if tx else [])
                    if re.fullmatch(r"GO:\d{7}", x)))
                if go:
                    a["Dbxref"] = go
                    if (f.start, f.end) == ci["first"]:
                        n_go += 1
            phase = f.phase if f.phase in ("0", "1", "2") else "0"
        elif typ in ("mRNA", "lnc_RNA"):
            if f.a("transcript_biotype") == "non_sense_mediated_decay":
                a["note"] = "nonsense-mediated decay candidate"
            if typ == "mRNA":
                cds_list = tx_cds[f.a("ID")]
                ci = cds_info.get(cds_list[0].a("ID"))
                if ci and ci["product"]:
                    a["product"] = ci["product"]
        source = f.source if args.keep_source else "."
        rows.append((seq_order[acc], acc, source, typ, f.start, f.end,
                     f.score if f.score else ".", f.strand, phase, a, g, f))

    # sort: by sequence, gene start/end, then hierarchy level, then start
    def gkey(r):
        g, f = r[10], r[11]
        if f is g:
            return (r[0], g.start, g.end, g.a("ID"), 0)
        is_tx = f.attrs.get("Parent", [None])[0] == g.a("ID")
        # transcript, then its own exons/CDS, then the next transcript
        return (r[0], g.start, g.end, g.a("ID"), 1, _tx_start(f), 0 if is_tx else 1,
                type_order.get(r[3], 9), r[4], r[5])

    tx_start = {}
    for f in feats:
        if f.attrs.get("Parent"):
            p = by_id.get(f.attrs["Parent"][0])
            if p is not None and f.type not in ("gene",) and p.type in ("gene",) :
                tx_start[f.a("ID")] = (f.start, f.end, f.a("ID"))

    def _tx_start(f):
        if f.type == "gene":
            return (0, 0, "")
        if f.a("ID") in tx_start:
            return tx_start[f.a("ID")]
        p = f.attrs.get("Parent", [None])[0]
        return tx_start.get(p, (0, 0, p or ""))

    rows.sort(key=gkey)

    taxid = args.taxid or lookup_taxid(args.assembly)
    if not taxid:
        die("could not get the taxon id of %s from ENA; pass --taxid" % args.assembly)

    gff_out = os.path.join(args.outdir, out_prefix + ".gff3.gz")
    used_acc = list(OrderedDict.fromkeys(r[1] for r in rows))
    used_acc.sort(key=lambda a: seq_order[a])
    n_written = 0
    with gzip.open(gff_out, "wt", compresslevel=6) as out:
        out.write("##gff-version 3\n")
        out.write("##species https://www.ebi.ac.uk/ena/taxonomy/rest/tax-id/%s\n" % taxid)
        for acc in used_acc:
            out.write("##sequence-region %s 1 %d\n" % (acc, gca[acc]["len"]))
        for r in rows:
            out.write("\t".join([r[1], r[2], r[3], str(r[4]), str(r[5]), r[6], r[7], r[8],
                                 fmt_attrs(r[9])]) + "\n")
            n_written += 1
        if not args.no_protein_fasta:
            out.write("##FASTA\n")
            for cid, ci in cds_info.items():
                prot = ci["protein"]
                out.write(">%s\n" % rename(cid))
                for i in range(0, len(prot), 60):
                    out.write(prot[i:i + 60] + "\n")
    log("  %d features on %d sequences -> %s" % (n_written, len(used_acc), gff_out))
    if args.keep_go:
        log("  GO terms written as Dbxref on %d CDSs" % n_go)

    # ---------------------------------------------------------- manifest
    manifest = os.path.join(args.outdir, out_prefix + ".manifest.txt")
    desc = args.description or (
        "Gene annotation of %s with locus tag prefix %s" % (args.assembly, out_tag))
    with open(manifest, "w") as fh:
        fh.write("NAME\t%s\n" % name)
        fh.write("STUDY\t%s\n" % args.study)
        fh.write("ANALYSIS_TYPE\tDECOUPLED_ANNOTATION\n")
        fh.write("PRIMARY_ID\t%s\n" % args.assembly)
        fh.write("GFF3\t%s\n" % os.path.basename(gff_out))
        fh.write("DESCRIPTION\t%s\n" % desc)
    log("Manifest: %s" % manifest)

    # ---------------------------------------------------------- validation
    jar = os.path.abspath(os.path.expanduser(args.webin_cli))
    status = 0
    if args.skip_validation:
        log("Validation skipped (--skip-validation)")
    elif not os.path.exists(jar):
        log("WARNING: webin-cli jar not found at %s: set WEBIN_CLI_JAR or --webin-cli. "
            "Download: https://github.com/enasequence/webin-cli/releases" % jar)
        status = 2
    elif not shutil.which("java"):
        log("WARNING: java not found on PATH (module load Java?): validation skipped")
        status = 2
    else:
        prots = {rename(cid): (ci["protein"], ci["phase5"]) for cid, ci in cds_info.items()}
        status = validate(args, jar, gff_out, manifest, used_acc, gca_seqs, out_prefix, prots)

    # ---------------------------------------------------------- submit cmd
    outdir_abs = os.path.abspath(args.outdir)
    log("\nTo submit (NOT run by this script), with your Webin password in $WEBIN_PASSWORD:")
    log("  cd %s && \\\n  java -jar %s -context annotation -manifest %s \\\n"
        "      -userName %s -passwordEnv WEBIN_PASSWORD -outputDir webin_output -submit" % (
            outdir_abs, jar, os.path.basename(manifest), args.webin_user or "Webin-XXXXX"))
    log("  (run it first with -validate instead of -submit, or add -test to use the test server)")
    sys.exit(status)


def validate(args, jar, gff_out, manifest, used_acc, gca_seqs, out_prefix, prots):
    """Offline validation with gff3tools inside webin-cli; webin-cli -validate if
    credentials are available."""
    tmp_fa = os.path.join(args.outdir, out_prefix + ".validation_seqs.fa")
    with open(tmp_fa, "wb") as fh:
        for acc in used_acc:
            # gff3tools needs "ID | {json}" headers to pick up the sequence
            fh.write(b'>' + acc.encode() + b' | {"description":"' + acc.encode() +
                     b'","molecule_type":"genomic DNA","topology":"linear"}\n')
            s = gca_seqs[acc]
            for i in range(0, len(s), 80):
                fh.write(s[i:i + 80] + b"\n")
    report = os.path.join(args.outdir, out_prefix + ".gff3tools_validation.log")
    cmd = ["java", "-Xmx8g", "-Dloader.main=%s" % GFF3TOOLS_MAIN, "-cp", jar, SPRING_LAUNCHER,
           "validation", "--sequence", tmp_fa, gff_out]
    log("\nValidating with ENA gff3tools (bundled in %s):\n  %s" %
        (os.path.basename(jar), " ".join(cmd)))
    with open(report, "w") as rep:
        p = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
        lines = [l for l in p.stdout.splitlines() if not l.startswith(("|-", "SLF4J"))
                 and not re.match(r"^\d\d:\d\d:\d\d,\d+ \|-", l)]
        rep.write("\n".join(lines) + "\n")
    # summarise: count messages per rule, show a few examples of each
    groups = OrderedDict()
    for l in lines:
        if not l.strip() or re.match(r"^\s+(at |\.\.\. \d+ more)", l) or l.startswith("INFO"):
            continue
        m = re.search(r"rule (\w+)", l)
        key = m.group(1) if m else re.sub(r'"[^"]*"|\d+', "#", l)[:90]
        groups.setdefault(key, []).append(l)
    for key, ls in groups.items():
        log("  | %7d x %s" % (len(ls), key))
        for l in ls[:2]:
            log("  |           e.g. " + l[:300])
    for l in lines:
        if "Validation completed" in l or "passed validations" in l:
            log("  | " + l)
    status = 0
    if p.returncode == 0:
        log("gff3tools validation PASSED (log: %s)" % report)
    else:
        log("gff3tools validation FAILED, exit %d (log: %s)" % (p.returncode, report))
        status = 3

    # gff3tools validation does not compare ##FASTA peptides with the CDS, so
    # cross-check our proteins against ENA's own conceptual translation
    ena_fa = os.path.join(args.outdir, out_prefix + ".ena_translation.fa")
    plain_gff = os.path.join(args.outdir, out_prefix + ".tmp_plain.gff3")
    with gzip.open(gff_out, "rb") as fi, open(plain_gff, "wb") as fo:
        shutil.copyfileobj(fi, fo)  # "translate" does not read .gz
    cmd = ["java", "-Xmx8g", "-Dloader.main=%s" % GFF3TOOLS_MAIN, "-cp", jar, SPRING_LAUNCHER,
           "translate", "--translation-mode", "fasta", "--sequence", tmp_fa, "-o", ena_fa,
           plain_gff]
    log("\nCross-checking proteins with ENA gff3tools translate")
    q = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    os.remove(plain_gff)
    if q.returncode != 0 or not os.path.exists(ena_fa):
        log("WARNING: gff3tools translate failed (exit %d):" % q.returncode)
        for l in [l for l in q.stdout.splitlines() if "|-" not in l and
                  "EXON_LENGTH" not in l and not l.startswith("\tat ")][-8:]:
            log("  | " + l)
    else:
        ena = {}
        for h, sq in read_fasta(ena_fa):
            ena[h.split()[0].split("|")[-1]] = sq.decode().rstrip("*")
        # gff3tools translate (5.5.1) ignores the phase of the 5'-most CDS segment, so
        # 5'-partial CDSs with phase 1/2 come out in the wrong frame or not at all.
        # It also turns a partial CDS's first codon into Met. Only other cases fail.
        same, phase_k, met_k, diff, notr = 0, [], [], [], []
        for k, (v, ph5) in prots.items():
            e = ena.get(k)
            if e == v:
                same += 1
            elif ph5 != 0:
                phase_k.append(k)
            elif e is not None and e[1:] == v[1:] and e[:1] == "M":
                met_k.append(k)
            elif e is None:
                notr.append(k)
            else:
                diff.append(k)
        log("  identical: %d | phase!=0 5'-partial (gff3tools ignores phase): %d | "
            "first codon shown as Met by gff3tools: %d | not translated: %d | DIFFERENT: %d" %
            (same, len(phase_k), len(met_k), len(notr), len(diff)))
        prots = {k: v[0] for k, v in prots.items()}
        if diff or notr or phase_k or met_k:
            dtsv = os.path.join(args.outdir, out_prefix + ".ena_translation_diff.tsv")
            with open(dtsv, "w") as fh:
                fh.write("cds_id\tstatus\tours\tena\n")
                for k in diff:
                    fh.write("%s\tdifferent\t%s\t%s\n" % (k, prots[k], ena[k]))
                for k in notr:
                    fh.write("%s\tnot_translated\t%s\t\n" % (k, prots[k]))
                for k in phase_k:
                    fh.write("%s\tphase_ignored_by_gff3tools\t%s\t%s\n" % (k, prots[k], ena.get(k, "")))
                for k in met_k:
                    fh.write("%s\tfirst_codon_met_by_gff3tools\t%s\t%s\n" % (k, prots[k], ena[k]))
            log("  details: %s" % dtsv)
        if diff or notr:
            log("WARNING: proteins differ from ENA's translation for reasons other than the "
                "known gff3tools quirks; check the diff file")
            status = 3
        if not args.keep_tmp:
            os.remove(ena_fa)
    if not args.keep_tmp:
        os.remove(tmp_fa)

    if args.webin_user and os.environ.get("WEBIN_PASSWORD"):
        cmd = ["java", "-jar", jar, "-context", "annotation",
               "-manifest", os.path.basename(manifest), "-userName", args.webin_user,
               "-passwordEnv", "WEBIN_PASSWORD", "-outputDir", "webin_output", "-validate"]
        log("\nValidating with webin-cli:\n  %s" % " ".join(cmd))
        q = subprocess.run(cmd, cwd=args.outdir, stdout=subprocess.PIPE,
                           stderr=subprocess.STDOUT, text=True)
        for l in [l for l in q.stdout.splitlines() if "|-" not in l][-30:]:
            log("  | " + l)
        if q.returncode != 0:
            log("webin-cli -validate FAILED (exit %d); reports in %s/webin_output" %
                (q.returncode, args.outdir))
            status = 3
        else:
            log("webin-cli -validate PASSED")
    else:
        log("(webin-cli -validate not run: needs --webin-user/$WEBIN_USERNAME and "
            "$WEBIN_PASSWORD)")
    return status


if __name__ == "__main__":
    main()
