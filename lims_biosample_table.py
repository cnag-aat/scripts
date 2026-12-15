#!/usr/bin/env python3
"""Draft the BioSample table for derive_biosamples.py from the CNAG LIMS.

Reads a runs table (the ERGA-submission metadata tsv; needs the columns
library_name and library_strategy), looks up in the LIMS which samples
(= nucleic-acid extracts, in LIMS terms) went into each library, and writes a
table with one row per sample to create:

  * one DERIVED sample per LIMS extract, derived from the specimen BioSample
    (--specimen), with organism_part from the LIMS material source;
  * for a library made from several extracts (pooled RNA or DNA), also a POOL
    row whose components are those derived samples; the library's runs then
    point to the pool.

Libraries that already have a BioSample (e.g. RNA samples a technician
registered in Webin) can be given with --existing; they get a row with that
accession, so derive_biosamples.py --runs still fills their runs, and nothing
is created for them.

The LIMS is only read (HTTP GET). The LIMS address and credentials come from a file
(e.g. cnag-lims.cnf) with the lines "URL <api base, ending in /lims/api/seq>",
"username NAME" and "password KEY" (the format of the old lims_*.pl config); the key goes in the Authorization
header, never in a URL.

Always review the output before using it: check the tissue names, that every
extract really comes from the given specimen, and the aliases.

Usage:
  lims_biosample_table.py -c cnag-lims.cnf -r runs.tsv -s SAMEA117984661 \\
      -t rScePer1 [--existing lookup.tsv] > rScePer1.biosamples.tsv

  --existing: a tsv with columns library_name and biosample_accession (other
  columns are ignored), e.g. a supplementary table.

Then, in ERGA-submission:
  get_submission_xmls/biosamples/derive_biosamples.py --runs runs.tsv rScePer1.biosamples.tsv
"""
import argparse
import csv
import json
import re
import sys
import urllib.error
import urllib.parse
import urllib.request

class Lims:
    def __init__(self, conf):
        c = {}
        for line in open(conf):
            p = line.split()
            if len(p) >= 2:
                c[p[0]] = p[1]
        missing = [k for k in ("URL", "username", "password") if k not in c]
        if missing:
            sys.exit("%s needs lines for: %s" % (conf, ", ".join(missing)))
        self.base = c["URL"].rstrip("/")
        self.host = self.base.split("/lims/")[0]
        self.auth = "ApiKey %s:%s" % (c["username"], c["password"])
        self.cache = {}

    def get(self, path, **params):
        key = (path, tuple(sorted(params.items())))
        if key in self.cache:
            return self.cache[key]
        q = {"format": "json", "limit": "0"}
        q.update(params)
        url = (self.host + path if path.startswith("/") else self.base + "/" + path)
        url += ("&" if "?" in url else "?") + urllib.parse.urlencode(q)
        req = urllib.request.Request(url, headers={"Authorization": self.auth,
                                                   "Accept": "application/json"})
        try:
            with urllib.request.urlopen(req, timeout=120) as r:
                d = json.loads(r.read().decode())
        except urllib.error.HTTPError as e:
            sys.exit("LIMS: HTTP %s for %s" % (e.code, path))
        except Exception as e:
            sys.exit("LIMS: request for %s failed (VPN?): %s" % (path, e))
        self.cache[key] = d
        return d


def nucleic(strategy):
    s = strategy.lower()
    if "rna" in s or s in ("est", "fl-cdna", "mirna-seq", "ncrna-seq"):
        return "RNA"
    if s == "hi-c":
        return "HiC"
    return "DNA"


def slug(s):
    return re.sub(r"[^A-Za-z0-9]+", "_", s).strip("_").lower()


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("-c", "--conf", required=True, help="LIMS credentials file")
    ap.add_argument("-r", "--runs", required=True, help="runs/metadata tsv")
    ap.add_argument("-s", "--specimen", required=True,
                    help="BioSample accession of the specimen all extracts come from")
    ap.add_argument("-t", "--tolid", required=True, help="ToLID, used in the aliases")
    ap.add_argument("--existing", help="tsv: library_name -> biosample_accession already registered")
    a = ap.parse_args()

    with open(a.runs, newline="") as fh:
        runs = [r for r in csv.DictReader(fh, delimiter="\t") if r.get("library_name")]
    libs = {}
    for r in runs:
        libs.setdefault(r["library_name"].strip(), r.get("library_strategy", "").strip())

    existing = {}
    if a.existing:
        with open(a.existing, newline="") as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                lib, acc = (r.get("library_name") or "").strip(), (r.get("biosample_accession") or "").strip()
                if lib and acc and acc != "-":
                    existing[lib] = acc

    lims = Lims(a.conf)
    out, seen_alias = [], set()
    extract_rows = {}          # LIMS sample barcode -> row
    names = set()

    def unique(alias):
        base, n = alias, 2
        while alias in seen_alias:
            alias = "%s_%d" % (base, n)
            n += 1
        seen_alias.add(alias)
        return alias

    for lib, strategy in libs.items():
        if lib in existing:
            out.append({"alias": unique("%s_%s" % (a.tolid, slug(lib))), "accession": existing[lib],
                        "libraries": lib, "comment": "existing (--existing)"})
            continue
        fli = lims.get("flowcell_lane_index/", library__name=lib)["objects"]
        barcodes = sorted({f["sample_barcode"] for f in fli if f.get("sample_barcode")})
        if not barcodes:
            print("WARNING: library %s not found in the LIMS; add it by hand" % lib, file=sys.stderr)
            out.append({"alias": unique("%s_%s" % (a.tolid, slug(lib))), "libraries": lib,
                        "comment": "NOT IN LIMS: fill in"})
            continue
        na = nucleic(strategy)
        members = []
        for bc in barcodes:
            if bc in extract_rows:
                members.append(extract_rows[bc])
                continue
            s = lims.get("sample/", barcode=bc)["objects"]
            s = s[0] if s else {}
            tube = "-"
            if s.get("primary_material"):
                tube = lims.get(s["primary_material"]).get("barcode") or "-"
            tissue = (s.get("material_source") or "").strip()
            names.add(s.get("name") or "?")
            what = {"RNA": "RNA extraction", "DNA": "DNA extraction", "HiC": "the Hi-C library"}[na]
            row = {
                "alias": unique("%s_%s_%s" % (a.tolid, slug(tissue or "tissue"), na)),
                "derived_from": a.specimen,
                "organism_part": tissue.upper() or "FILL_IN",
                "description": "%s tissue of specimen %s (BioSample %s) used for %s (CNAG %s%s)."
                               % (tissue.capitalize() or "?", a.tolid, a.specimen, what, bc,
                                  "" if tube == "-" else ", tube " + tube),
                "libraries": "",
                "comment": "LIMS sample %s %s, %s" % (bc, s.get("name", "?"),
                                                      "pooled individuals!" if s.get("pooled_individuals") else
                                                      "extraction: %s" % (s.get("extraction_method") or "-")),
            }
            extract_rows[bc] = row
            out.append(row)
            members.append(row)
        if len(members) == 1:
            m = members[0]
            m["libraries"] = ",".join(x for x in (m["libraries"], lib) if x)
        else:
            out.append({"alias": unique("%s_%s_pool_%s" % (a.tolid, na, slug(lib))),
                        "composed_of": ",".join(m["alias"] for m in members),
                        "libraries": lib,
                        "comment": "library %s made from %d extracts" % (lib, len(members))})

    # pools must come after their components
    out.sort(key=lambda r: 1 if r.get("composed_of") else 0)
    cols = ["alias", "accession", "derived_from", "composed_of", "organism_part",
            "libraries", "title", "description", "comment"]
    w = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    w.writerow(cols)
    for r in out:
        w.writerow([r.get(c) or "-" for c in cols])
    print("LIMS sample names seen: %s. Check they all belong to specimen %s."
          % (", ".join(sorted(names)) or "-", a.specimen), file=sys.stderr)


if __name__ == "__main__":
    main()
