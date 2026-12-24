#!/usr/bin/env python3
"""Sort a genome assembly multi-FASTA into a canonical chromosome order.

Order produced: numbered autosomes (SUPER_1, SUPER_2, ... SUPER_N, sorted
numerically, not alphanumerically) with any "_unloc_" scaffolds interspersed
right after their parent (SUPER_1, SUPER_1_unloc_1, SUPER_1_unloc_2, SUPER_2,
...); then sex chromosomes (X1, X2, ... / X, Y / Z, W ...) with their unlocs;
then the mitochondrial genome (matched by name pattern); then unplaced
scaffolds, sorted longest-to-shortest and renamed unplaced_0001, ... with a
lookup table recording the rename. Also emits an ENA-format chromosome list
file for the assembled chromosomes (Linear-Chromosome; mitogenome
Circular-Chromosome). Text after the sequence name in the headers is dropped.

The FASTA is memory-mapped and records are relocated by byte range rather
than parsed into Biopython-style objects, so multi-gigabyte assemblies sort
in one pass without loading sequence data into Python objects.

Usage:
    sort_assembly.py INPUT.fa --out-prefix PREFIX [options]

Outputs (given --out-prefix PREFIX):
    PREFIX.sorted.fa                 reordered/renamed assembly
    PREFIX.unplaced_rename.tsv       old_name  new_name  length_bp
    PREFIX.chromosome_list.tsv       ENA chromosome list (chromosomes only)
    PREFIX.unlocalised_list.tsv      ENA unlocalised list (only if any unlocs)
"""
import argparse
import mmap
import re
import sys
from collections import Counter

DEFAULT_PREFIXES = "SUPER,CHR,CHROMOSOME"

SEX_ORDER = {"X": 0, "Y": 1, "Z": 2, "W": 3}


def build_regexes(prefixes):
    p = "|".join(re.escape(x) for x in prefixes)
    autosome = re.compile(
        rf"(?i)^(?:{p})_?(?P<num>\d+)(?:_unloc_?(?P<unlocnum>\d+))?(?P<rest>.*)$"
    )
    sex = re.compile(
        rf"(?i)^(?:{p})_?(?P<sex>X\d*|Y|Z|W)(?:_unloc_?(?P<unlocnum>\d+))?(?P<rest>.*)$"
    )
    mito = re.compile(r"(?i)(?:^|_)(?:MT|MITO|MITOCHONDRION|MITOCHONDRIA)(?:_|$)")
    return autosome, sex, mito


MITO_UNLOC_RE = re.compile(r"(?i)_unloc_?(\d+)")


def sex_sort_key(label):
    m = re.match(r"(?i)^(X)(\d*)$|^(Y)$|^(Z)$|^(W)$", label)
    letter = next(g for g in m.groups() if g and g.isalpha())
    num = m.group(2)
    num = int(num) if num else 0
    return (SEX_ORDER[letter.upper()], num)


def classify(header_id, autosome_re, sex_re, mito_re):
    """Return (category, sort_key, unlocnum) for a FASTA record id.

    category is one of 'autosome', 'sex', 'mito', 'unplaced'.
    """
    if mito_re.search(header_id):
        m = MITO_UNLOC_RE.search(header_id)
        unloc = int(m.group(1)) if m else 0
        return "mito", (0, unloc), unloc

    m = autosome_re.match(header_id)
    if m:
        unloc = int(m.group("unlocnum")) if m.group("unlocnum") else 0
        return "autosome", (int(m.group("num")), unloc), unloc

    m = sex_re.match(header_id)
    if m:
        unloc = int(m.group("unlocnum")) if m.group("unlocnum") else 0
        return "sex", (sex_sort_key(m.group("sex")), unloc), unloc

    return "unplaced", None, 0


def index_fasta(mm):
    """Scan the mmap once, yielding (id, header_start, seq_start, seq_end, length)."""
    size = len(mm)
    pos = mm.find(b">")
    if pos != 0:
        raise ValueError("input does not start with a FASTA header ('>')")
    records = []
    while pos != -1 and pos < size:
        header_end = mm.find(b"\n", pos)
        if header_end == -1:
            header_end = size
            seq_start = size
        else:
            seq_start = header_end + 1
        header_line = mm[pos + 1 : header_end].decode("ascii", "replace")
        rec_id = header_line.split()[0] if header_line.split() else ""
        next_pos = mm.find(b"\n>", seq_start - 1)
        if next_pos == -1:
            seq_end = size
            next_header = -1
        else:
            seq_end = next_pos + 1
            next_header = next_pos + 1
        seq_block = mm[seq_start:seq_end]
        length = len(seq_block) - seq_block.count(b"\n")
        records.append((rec_id, pos, seq_start, seq_end, length))
        pos = next_header
    return records


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("fasta", help="input multi-FASTA assembly")
    ap.add_argument("--out-prefix", required=True, help="prefix for output files")
    ap.add_argument(
        "--prefixes",
        default=DEFAULT_PREFIXES,
        help=f"comma-separated chromosome-name prefixes to recognize (default: {DEFAULT_PREFIXES})",
    )
    ap.add_argument(
        "--species-name",
        default=None,
        help="optional species/assembly tag used only in progress messages",
    )
    args = ap.parse_args()

    prefixes = [x.strip() for x in args.prefixes.split(",") if x.strip()]
    autosome_re, sex_re, mito_re = build_regexes(prefixes)

    with open(args.fasta, "rb") as fh:
        mm = mmap.mmap(fh.fileno(), 0, access=mmap.ACCESS_READ)
        records = index_fasta(mm)

        ids = [r[0] for r in records]
        dupes = [name for name, n in Counter(ids).items() if n > 1]
        if dupes:
            print(f"WARNING: {len(dupes)} duplicate sequence name(s) in input: {', '.join(dupes[:20])}"
                  + (" ..." if len(dupes) > 20 else ""), file=sys.stderr)

        autosomes, sexes, mitos, unplaced = [], [], [], []
        for rec in records:
            rec_id = rec[0]
            category, key, unloc = classify(rec_id, autosome_re, sex_re, mito_re)
            if category == "autosome":
                autosomes.append((key, rec))
            elif category == "sex":
                sexes.append((key, rec))
            elif category == "mito":
                mitos.append((key, rec))
            else:
                unplaced.append(rec)

        autosomes.sort(key=lambda x: x[0])
        sexes.sort(key=lambda x: x[0])
        mitos.sort(key=lambda x: x[0])

        unplaced_names = [r[0] for r in unplaced]
        unplaced_dupes = [name for name, n in Counter(unplaced_names).items() if n > 1]
        if unplaced_dupes:
            print(f"WARNING: {len(unplaced_dupes)} duplicate name(s) among unplaced sequences: "
                  f"{', '.join(unplaced_dupes[:20])}" + (" ..." if len(unplaced_dupes) > 20 else ""),
                  file=sys.stderr)

        unplaced.sort(key=lambda r: r[4], reverse=True)

        pad = max(1, len(str(len(unplaced))))
        rename_lookup = []
        renamed_unplaced = []
        for i, rec in enumerate(unplaced, start=1):
            new_name = f"unplaced_{i:0{pad}d}"
            rename_lookup.append((rec[0], new_name, rec[4]))
            renamed_unplaced.append((new_name, rec))

        ordered = (
            [(rec[0], rec) for _, rec in autosomes]
            + [(rec[0], rec) for _, rec in sexes]
            + [(rec[0], rec) for _, rec in mitos]
            + renamed_unplaced
        )

        out_fasta = f"{args.out_prefix}.sorted.fa"
        with open(out_fasta, "wb") as out:
            for out_name, rec in ordered:
                _, _, seq_start, seq_end, _ = rec
                # only the name: descriptions must not reach the sorted FASTA
                out.write(b">" + out_name.encode("ascii") + b"\n")
                out.write(mm[seq_start:seq_end])

        mm.close()

    with open(f"{args.out_prefix}.unplaced_rename.tsv", "w") as f:
        f.write("old_name\tnew_name\tlength_bp\n")
        for old, new, length in rename_lookup:
            f.write(f"{old}\t{new}\t{length}\n")

    chrom_rows = []
    for key, rec in autosomes:
        if key[-1] != 0:
            continue  # unlocalised scaffold, not a chromosome-level sequence
        chrom_rows.append((rec[0], str(key[0]), "Linear-Chromosome", ""))
    for key, rec in sexes:
        if key[-1] != 0:
            continue
        m = sex_re.match(rec[0])
        chrom_rows.append((rec[0], m.group("sex").upper(), "Linear-Chromosome", ""))
    for key, rec in mitos:
        if key[-1] != 0:
            continue
        chrom_rows.append((rec[0], "MT", "Circular-Chromosome", "Mitochondrion"))

    with open(f"{args.out_prefix}.chromosome_list.tsv", "w") as f:
        for object_name, chrom_name, chrom_type, location in chrom_rows:
            f.write(f"{object_name}\t{chrom_name}\t{chrom_type}\t{location}\n")

    unloc_rows = []
    for group, sort_re in ((autosomes, autosome_re), (sexes, sex_re)):
        parent_by_key = {}
        for key, rec in group:
            if key[-1] == 0:
                parent_by_key[key[0]] = rec[0]
        for key, rec in group:
            if key[-1] != 0:
                parent = parent_by_key.get(key[0])
                if parent:
                    unloc_rows.append((rec[0], parent))

    if unloc_rows:
        with open(f"{args.out_prefix}.unlocalised_list.tsv", "w") as f:
            for object_name, associated_chrom in unloc_rows:
                f.write(f"{object_name}\t{associated_chrom}\n")

    def primary_count(group):
        return sum(1 for key, _ in group if key[-1] == 0)

    autosome_unloc = len(autosomes) - primary_count(autosomes)
    sex_unloc = len(sexes) - primary_count(sexes)
    mito_unloc = len(mitos) - primary_count(mitos)
    total_unloc = autosome_unloc + sex_unloc + mito_unloc

    print(f"autosomes: {primary_count(autosomes)}  sex: {primary_count(sexes)}  mito: {primary_count(mitos)}  "
          f"unloc: {total_unloc}  unplaced: {len(unplaced)}")
    print(f"wrote {out_fasta}")
    print(f"wrote {args.out_prefix}.unplaced_rename.tsv")
    print(f"wrote {args.out_prefix}.chromosome_list.tsv")
    if unloc_rows:
        print(f"wrote {args.out_prefix}.unlocalised_list.tsv")


if __name__ == "__main__":
    main()
