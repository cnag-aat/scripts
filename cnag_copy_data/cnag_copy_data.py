#!/usr/bin/env python3
"""
cnag_copy_data.py - copy CNAG production sequencing data into per-project folders.

Replaces lims_sync_studies.pl and lims_aat_runs_sync_v14.pl.

For every LIMS subproject selected (by default: all subprojects assigned to the
AAT team for analysis), the script

  1. reads the LIMS: subproject -> flowcell lanes -> sample, flowcell, machine;
  2. finds the data on the production file systems (Illumina, ONT, PacBio);
  3. copies it, under a new name, into

       <basedir>/by_project/<PROJECT>_<Species>/<ReadType>_<Tube>_<Sample>/
           fastq/   FASTQ files (+ .md5)
           bam/     BAM files   (+ .md5, .pbi)
           cram/    CRAM files  (+ .md5, .crai)
           qc/<file base name>/   run reports, QC plots, statistics

     Nothing is copied or linked into a "copy" directory any more.
     ONT FASTQ headers are shortened with fastq_shorten_headers on the way;
     ONT BAM/CRAM files are copied and a FASTQ is made from them.
     Every data file gets a "<file>.md5" next to it;
  4. writes AAT_runs_<tag>.tsv, ready for ERGA-submission (get_ENA_xml_files.py):
     one line per data file with md5, yield, N50, quality, library protocol and
     the ENA sample details (tolid, BioSample, names, sample coordinator) looked
     up in a --samples table, COPO, BioSamples and ENA taxonomy; and
     AAT_status_<tag>.tsv (per species and read type), which --load-tracker
     loads into the GTC tracker for BGE / CBP.

Copies are restartable: a file counts as done once its .md5 exists, and data
is written to "<file>.partial" first, so a killed job leaves no half file
under the final name. Re-running the same command only does what is missing.

Run it inside SLURM: with --submit the script submits one job per LIMS study.
See README.md for examples and `cnag_copy_data.py --help` for all options.

Needs Python >= 3.9 (standard library only), samtools (ONT BAM/CRAM and
--hifi-fastq) and fastq_shorten_headers (ONT FASTQ). pigz is used when found,
otherwise gzip.
"""
from __future__ import annotations

import argparse
import fnmatch
import glob
import hashlib
import json
import logging
import os
import re
import shlex
import shutil
import stat
import subprocess
import sys
import threading
import time
import urllib.error
import urllib.parse
import urllib.request
from dataclasses import dataclass, field
from datetime import datetime
from pathlib import Path
from typing import Dict, List, Optional, Tuple

# =============================================================================
# Settings: edit here when paths or conventions change
# =============================================================================

LIMS_CONF = "/home/groups/assembly/talioto/erga_scripts/cnag-lims.cnf"
LIMS_URL = "https://lims.cnag.cat/lims/api/seq"   # overridden by URL in the conf file

BASEDIR = "/scratch_isilon/groups/assembly/data/production"
PROJECT_DIR = "by_project"                        # <basedir>/by_project/...

# Where the sequencing data are found
ILLUMINA_ROOTS = [
    # <root>/<flowcell>/<lane>/fastq/<flowcell>_<lane>_<index>_<1|2>.fastq.gz (or .cram)
    "/scratch_isilon/groups/pbt/production/fastq",
]
ONT_ROOTS = [
    # <root>/<run folder containing the flowcell id>/<flowcell>_<run>_<index>.fastq.gz
    # or <root>/<...flowcell...basecalling...>/**/*.bam|*.cram
    "/scratch_isilon/groups/pbt/data/project/production/promethion01/Runs",
    "/scratch_isilon/groups/pbt/data/project/production/promethion02/Runs",
    "/scratch_isilon/groups/pbt/data/project/production/promethion03/Runs",
    "/scratch_isilon/groups/pbt/data/project/production/promethion04/Runs",
    "/scratch_isilon/groups/pbt/data/project/production/gridion01/Runs",
]
REVIO_ROOTS = [
    # <root>/<run>/<cell>/hifi_reads/<movie>.hifi_reads.<barcode>.bam
    "/production/revio01/Runs",
]

FASTQ_SHORTEN_HEADERS = "/groups/assembly/software/bin/fastq_shorten_headers"
ONT_HEADER_FIELDS = 2               # keep "@<read id> runid=..." like the old perl code
MIN_ONT_BASECALLED_BYTES = 10 * 1024 ** 3   # ignore small BAM/CRAM in basecalling folders

# Extra files copied next to the data into qc/<file base name>/ (glob patterns,
# matched in the folder that holds the data file)
ONT_EXTRAS = ["RunInfo", "qc_plots", "Nanoplot_*", "report_*", "final_summary*",
              "*_summary.csv"]
PACBIO_EXTRAS = ["metadata", "statistics"]       # matched in the SMRT cell folder
EXTRAS_EXCLUDE = ["pod5", "fast5*", "*.pod5", "*fast5*", "*backup*", "*.sbatch",
                  "*.err", "*.out", "*.list", "*.done"]

# LIMS ids
AAT_TEAM = 6                         # subproject "analysis" team of the AAT
PROJECT_IDS = {"bge": 1323, "cbp": 1056}
FLOWCELL_STATUS_FASTQ_READY = 7      # Illumina flowcell status: FASTQs available

# Tracking-database loaders (BGE / CBP only)
ERGA_SCRIPTS = "/home/groups/assembly/talioto/erga_scripts"
TRACKER_CONF = {"bge": f"{ERGA_SCRIPTS}/ergastream-sequencing.cnf",
                "cbp": f"{ERGA_SCRIPTS}/cbp-assembly.cnf"}

# SLURM defaults for --submit
SLURM_ACCOUNT = "sa_assembly"
SLURM_PARTITION = "research"         # 12 h limit; use research_long for more
SLURM_TIME = "12:00:00"
SLURM_CPUS = 8
SLURM_MEM = "16G"
SLURM_MODULES = "SAMtools"           # module(s) loaded in each job

# Values written to the runs/status tables (same as the old scripts)
RECIPE = {"Illumina": "ONT60", "ONT": "ONT60", "PacBio": "HIFI25"}
STATUS_RECIPE = "ONT60"
INSTRUMENT = {"NS6000": "Illumina NovaSeq 6000", "NovaSeqXPlus": "Illumina NovaSeq X"}

RUN_COLUMNS = (
    "center scientific_name tolid common_names biosample_accession sample_tube_or_well_id "
    "sample_coordinator recipe aim locus_tag alt_assembly alt_annotation instrument "
    "library_name library_selection library_strategy exp_attr lib_attr yield "
    "forward_file_name forward_file_md5 reverse_file_name reverse_file_md5 "
    "native_file_name native_file_md5 read_n50 read_quality").split()
# Extra columns after the standard ones: ignored by get_ENA_xml_files.py, except
# read_type, which it uses (ONT, Illumina, Hi-C or Hifi).
EXTRA_COLUMNS = (
    "read_type taxon_id sex lifestage library_protocol read_length subproject "
    "sample_barcode sample_name flowcell lane index fastq_file_name fastq_file_md5 "
    "local_dir source_file").split()
STATUS_COLUMNS = ("center scientific_name tolid_prefix recipe instrument "
                  "library_strategy status notes").split()

CHUNK = 16 * 1024 * 1024             # read/write block for copies and md5

log = logging.getLogger("cnag_copy_data")


class DataError(Exception):
    """Data missing or a copy/conversion that failed."""


# =============================================================================
# Small helpers
# =============================================================================

def safe_name(text: str) -> str:
    """Folder-name form: spaces and odd characters become '_'."""
    return re.sub(r"[^A-Za-z0-9._-]+", "_", str(text).strip()).strip("_")


def safe_token(text: str) -> str:
    """File-name field: like safe_name but without dots (dots separate fields)."""
    return safe_name(text).replace(".", "_")


def uri_id(uri) -> str:
    """'/lims/api/seq/passfail/2/' -> '2'.  (The perl code returned '' here.)"""
    return str(uri or "").rstrip("/").rsplit("/", 1)[-1]


def to_bp(megabases) -> int:
    """LIMS yields are in Mb (or millions of clusters)."""
    try:
        return int(round(float(megabases or 0) * 1_000_000))
    except (TypeError, ValueError):
        return 0


def one_line(text) -> str:
    """Notes for a TSV cell: no tabs or new lines."""
    return re.sub(r"\s+", " ", re.sub(r"\s*\n\s*", "; ", str(text or ""))).strip()


def which(tool: str) -> Optional[str]:
    if os.path.isfile(tool) and os.access(tool, os.X_OK):
        return tool
    return shutil.which(os.path.basename(tool))


# =============================================================================
# LIMS (read-only)
# =============================================================================

def read_conf(path: str) -> Dict[str, str]:
    """Config file: one 'key value' per line with URL, username, password."""
    try:
        lines = Path(path).read_text().splitlines()
    except OSError as e:
        sys.exit(f"Cannot read LIMS config {path}: {e}. Give it with --conf.")
    conf = {}
    for line in lines:
        parts = line.split(None, 1)
        if len(parts) == 2:
            conf[parts[0]] = parts[1].strip()
    for key in ("username", "password"):
        if key not in conf:
            sys.exit(f"LIMS config {path} has no '{key}' line")
    return conf


class Lims:
    """GET-only client for the LIMS Tastypie API. Answers are cached per URL.
    The API key goes in the Authorization header, never in the URL (so it does
    not end up in logs)."""

    def __init__(self, conf_path: str):
        conf = read_conf(conf_path)
        self.base = conf.get("URL", LIMS_URL).rstrip("/")
        self.host = self.base.split("/lims/")[0]
        self.auth = f"ApiKey {conf['username']}:{conf['password']}"
        self.cache: Dict[str, dict] = {}

    def get(self, path: str, **params) -> dict:
        """path: an endpoint ('subproject/') or a resource URI ('/lims/api/...')."""
        url = self.host + path if path.startswith("/") else f"{self.base}/{path}"
        query = {"format": "json", "limit": "0"}
        query.update({k: str(v) for k, v in params.items()})
        url += ("&" if "?" in url else "?") + urllib.parse.urlencode(query)
        if url in self.cache:
            return self.cache[url]
        log.debug("LIMS GET %s", url)
        last_error = None
        for attempt in range(1, 6):
            request = urllib.request.Request(
                url, headers={"Authorization": self.auth, "Accept": "application/json"})
            try:
                with urllib.request.urlopen(request, timeout=120) as reply:
                    data = json.loads(reply.read().decode())
                self.cache[url] = data
                return data
            except urllib.error.HTTPError as e:
                if e.code < 500:
                    raise RuntimeError(f"LIMS answered HTTP {e.code} for {path} {params}")
                last_error = e
            except (urllib.error.URLError, OSError, ValueError) as e:
                last_error = e
            log.warning("LIMS request failed (%s), attempt %d of 5", last_error, attempt)
            time.sleep(5 * attempt)
        raise RuntimeError(f"LIMS unreachable for {path}: {last_error}")

    def objects(self, path: str, **params) -> List[dict]:
        return self.get(path, **params).get("objects") or []

    def first(self, path: str, **params) -> dict:
        found = self.objects(path, **params)
        return found[0] if found else {}


@dataclass
class Subproject:
    id: int
    name: str
    study_id: Optional[int]
    study_name: str
    application: str
    notes: str
    threshold_bp: int
    ready_for_sampleprep: bool
    data_transfer_ready: bool

    @property
    def project_prefix(self) -> str:
        """'PASCUALJUA_03' -> 'PASCUALJUA', 'BGE_12' -> 'BGE'."""
        return re.sub(r"_\d+", "", self.name, count=1)

    @property
    def species_dir(self) -> str:
        if self.study_name.strip():
            return f"{self.project_prefix}_{safe_name(self.study_name)}"
        return self.project_prefix


@dataclass
class Lane:
    """One flowcell lane (Illumina), flowcell (ONT) or SMRT cell (PacBio) of a library."""
    sp: Subproject
    flowcell: str
    lane: str
    index: str
    library: str
    sample_barcode: str
    sample_name: str
    organism: str
    tube_id: str            # primary material barcode(s), for the TSV
    platform: str           # Illumina | ONT | PacBio
    model: str              # instrument name for the TSV
    read_type: str          # e.g. Illumina_HiC, ONT_WGS, PacBio_WGS
    strategy: str           # WGS | RNA-Seq | Hi-C
    selection: str          # RANDOM | PolyA
    yield_bp: int
    # extra details for the ENA submission
    tax_id: str = ""
    protocol: str = ""      # library construction protocol (LIMS sample prep protocol)
    read_length: str = ""   # e.g. 2x151 (Illumina)
    sex: str = ""
    lifestage: str = ""
    ena: Dict[str, str] = field(default_factory=dict)   # filled by SampleInfo

    @property
    def ena_read_type(self) -> str:
        """read_type vocabulary of ERGA-submission's get_ENA_xml_files.py."""
        if self.platform == "Illumina":
            return "Hi-C" if self.strategy == "Hi-C" else "Illumina"
        return "ONT" if self.platform == "ONT" else "Hifi"

    def base_name(self, run=None, with_index=True) -> str:
        """<barcode>.<sample>.<subproject>.<flowcell>.<lane or run>.<index> (old naming)."""
        parts = [self.sample_barcode, safe_token(self.sample_name), self.sp.name, self.flowcell]
        if with_index:
            parts += [str(run if run is not None else self.lane), self.index]
        return ".".join(parts)

    def species_path(self, cfg: "Config") -> Path:
        return cfg.project_root / self.sp.species_dir

    def sample_path(self, cfg: "Config") -> Path:
        tube = "pool" if "," in self.tube_id else (safe_name(self.tube_id) or "noPM")
        return self.species_path(cfg) / safe_name(
            f"{self.read_type}_{tube}_{safe_token(self.sample_name)}")


def classify(machine: str, application: str):
    """(platform, model, read_type, strategy, selection) or None if unsupported."""
    model = INSTRUMENT.get(machine, machine or "")
    if model.lower().startswith("illumina"):
        platform = "Illumina"
    elif re.search(r"PacBio|Revio|Sequel", model, re.I):
        platform = "PacBio"
    elif re.search(r"ION$", model, re.I):          # PromethION, GridION, MinION
        platform = "ONT"
    else:
        return None
    if re.search(r"Hi-?C|Pore-?C", application, re.I):
        kind, strategy = "HiC", "Hi-C"
    elif re.search(r"RNA-?Seq|cDNA|Iso-?Seq", application, re.I):
        kind, strategy = "RNA", "RNA-Seq"
    elif re.search(r"WG-?Seq", application, re.I):
        kind, strategy = "WGS", "WGS"
    else:
        return None
    selection = "PolyA" if re.search(r"mRNA", application, re.I) else "RANDOM"
    return platform, model, f"{platform}_{kind}", strategy, selection


def find_subprojects(lims: Lims, args) -> List[Subproject]:
    """The subprojects selected on the command line."""
    filters: Dict[str, object] = {}
    if args.project:
        filters["project"] = args.project
    for name in ("bge", "cbp"):
        if getattr(args, name):
            filters["project"] = PROJECT_IDS[name]
    if args.open:
        filters["status"] = 1
    study = args.study
    if args.study_name:
        found = lims.first("study/", name=args.study_name)
        if not found:
            sys.exit(f"No LIMS study named {args.study_name!r}")
        study = found["id"]
    if study:
        filters["study"] = study
    if args.subproject_name:
        filters["subproject_name"] = args.subproject_name
    # The team filter only applies when no study/subproject is named: naming a
    # study takes all of its subprojects (as lims_sync_studies.pl did).
    named = study or args.subproject or args.subproject_name
    if args.team and not named:
        filters["analysis"] = args.team

    if args.subproject:
        records = [lims.get(f"subproject/{sid}/") for sid in args.subproject]
    else:
        log.info("LIMS: subprojects with %s", filters)
        records = lims.objects("subproject/", **filters)
    log.info("LIMS: %d subproject(s) selected", len(records))

    subprojects = []
    for r in records:
        study_rec = r.get("study") if isinstance(r.get("study"), dict) else {}
        app = lims.get(r["application"]).get("name", "") if r.get("application") else ""
        subprojects.append(Subproject(
            id=r["id"], name=r["subproject_name"],
            study_id=study_rec.get("id"), study_name=study_rec.get("name") or "",
            application=app, notes=r.get("lab_comments") or "",
            threshold_bp=to_bp(r.get("threshold_value")),
            ready_for_sampleprep=bool(r.get("ready_for_sampleprep")),
            data_transfer_ready=bool(r.get("data_transfer_ready"))))
    return subprojects


def tube_id_for(lims: Lims, sample: dict, sp: Subproject) -> str:
    """Primary-material barcode of the sample. For a pool without its own primary
    material: the primary materials of the other samples of the subproject."""
    if sample.get("primary_material"):
        return lims.get(sample["primary_material"]).get("barcode") or ""
    others = lims.objects("sample/", subprojects=sp.id)
    if not any("pool" in (s.get("name") or "").lower() for s in others):
        return ""
    barcodes = [lims.get(s["primary_material"]).get("barcode") or ""
                for s in others if s.get("primary_material")
                and "pool" not in (s.get("name") or "").lower()]
    return ",".join(b for b in barcodes if b)


def lanes_of(lims: Lims, sp: Subproject, cfg: "Config") -> List[Lane]:
    """All flowcell lanes of the subproject's libraries that pass the filters."""
    lanes = []
    for rec in lims.objects("flowcell_lane_index/", library__subprojects__subproject_name=sp.name):
        where = f"{sp.name} {rec.get('flowcell_name')} lane {rec.get('lane_number')}"
        passfail = uri_id(rec.get("passfail"))          # 1 pass, 2 fail, 3 waiting
        if passfail == "2" and not cfg.include_failed:
            log.info("%s: failed QC in the LIMS, skipped", where)
            continue
        sample = lims.first("sample/", barcode=rec.get("sample_barcode"))
        flowcell = lims.first("flowcell/", name=rec.get("flowcell_name"))
        machine = (flowcell.get("machine_type") or {}).get("name", "")
        kind = classify(machine, sp.application)
        if kind is None:
            log.warning("%s: machine %r / application %r not supported, skipped",
                        where, machine, sp.application)
            continue
        platform, model, read_type, strategy, selection = kind
        if platform == "Illumina" and uri_id(flowcell.get("flowcell_status")) != str(cfg.fc_status):
            log.info("%s: FASTQs not available yet (flowcell status %s), skipped",
                     where, uri_id(flowcell.get("flowcell_status")))
            continue
        if read_type == "Illumina_RNA":
            yield_bp = to_bp(rec.get("clusters_pass_filt_millions"))   # read pairs, as before
        else:
            yield_bp = to_bp(rec.get("yield_pass_filt") or rec.get("total_yield"))
        index = str(rec.get("index_compact_name") or "NA")
        if platform == "ONT" and index == "NA":
            index = "0"
        organism_rec = sample.get("organism") or {}
        organism = organism_rec.get("name") or sp.study_name
        library = lims.get(rec["library"]) if rec.get("library") else {}
        primary = lims.get(sample["primary_material"]) if sample.get("primary_material") else {}
        length = flowcell.get("read_length") or {}
        read_length = ""
        if platform == "Illumina" and length.get("length"):
            read_length = f"{length.get('pe_se') or 1}x{length['length']}"
        lanes.append(Lane(
            sp=sp, flowcell=rec["flowcell_name"], lane=str(rec.get("lane_number")),
            index=index, library=rec.get("library_name") or "-",
            sample_barcode=sample.get("barcode") or rec.get("sample_barcode") or "",
            sample_name=sample.get("name") or "", organism=organism,
            tube_id=tube_id_for(lims, sample, sp), platform=platform, model=model,
            read_type=read_type, strategy=strategy, selection=selection,
            yield_bp=yield_bp, tax_id=str(organism_rec.get("tax_id") or ""),
            protocol=(library.get("sample_prep_protocol") or {}).get("name") or "",
            read_length=read_length, sex=primary.get("sex_erga") or "",
            lifestage=primary.get("lifestage") or ""))
    return lanes


# =============================================================================
# ENA sample metadata: tolid, BioSample, names, sample coordinator
# =============================================================================

def norm_key(key: str) -> str:
    """'AccNo_Biosample', 'biosample accession' -> 'accnobiosample', 'biosampleaccession'."""
    return re.sub(r"[^a-z0-9]", "", str(key).lower())


def pick(record: dict, *names: str) -> str:
    """First non-empty value of record for any of names (compared loosely)."""
    keys = {norm_key(k): v for k, v in record.items()}
    for name in names:
        value = keys.get(norm_key(name))
        if isinstance(value, list):                 # BioSamples: [{"text": ...}]
            value = value[0].get("text") if value and isinstance(value[0], dict) else None
        value = str(value or "").strip()
        if value and value.upper() not in ("-", "NA", "N/A", "NOT_PROVIDED", "NOT PROVIDED",
                                           "NOT_COLLECTED", "NOT_APPLICABLE", "NOT APPLICABLE"):
            return value
    return ""


TOLID = ("TolID", "tolid", "public_name")
BIOSAMPLE = ("AccNo_Biosample", "biosample_accession", "biosampleAccession")
TAXON = ("Taxon ID", "TAXON_ID", "taxon_id", "taxId")
COMMON = ("common_names", "common_name", "COMMON_NAME")
COORDINATOR = ("sample_coordinator", "SAMPLE_COORDINATOR", "sample coordinator")
TUBE = ("Primary Material Barcode", "TUBE_OR_WELL_ID", "sample_tube_or_well_id",
        "tube or well id")


def fetch_json(url: str) -> Optional[object]:
    """GET a public JSON service; None (with a warning) if it fails."""
    request = urllib.request.Request(url, headers={"Accept": "application/json",
                                                   "User-Agent": "cnag_copy_data"})
    for attempt in (1, 2):
        try:
            with urllib.request.urlopen(request, timeout=60) as reply:
                return json.loads(reply.read().decode())
        except urllib.error.HTTPError as e:
            if e.code == 404:
                return None
            problem = e
        except (urllib.error.URLError, OSError, ValueError) as e:
            problem = e
        time.sleep(3 * attempt)
    log.warning("lookup failed: %s (%s)", url, problem)
    return None


class SampleInfo:
    """Fills the ENA columns of the runs table for each tube (primary material),
    from, in this order:
      1. a sample table given with --samples (TSV; e.g. the ERGA "Table S" with
         columns Primary Material Barcode, TolID, Taxon ID, AccNo_Biosample);
      2. COPO, the ERGA sample broker (looked up by tube or well id);
      3. EBI BioSamples (by BioSample accession, for what is still missing);
      4. ENA taxonomy (by taxon id): scientific and common name.
    Steps 2-4 are public web services; --offline skips them."""

    COPO_URL = "https://copo-project.org/api/sample/sample_field/TUBE_OR_WELL_ID/{}"
    BIOSAMPLES_URL = "https://www.ebi.ac.uk/biosamples/samples/{}"
    TAXONOMY_URL = "https://www.ebi.ac.uk/ena/taxonomy/rest/tax-id/{}"

    def __init__(self, table: Optional[str] = None, online: bool = True):
        self.online = online
        self.table = self.read_table(table) if table else {}
        self.cache: Dict[str, Dict[str, str]] = {}
        self.taxa: Dict[str, dict] = {}

    @staticmethod
    def read_table(path: str) -> Dict[str, dict]:
        """Rows by tube id. The header is the first line naming a tube column."""
        rows = [line.rstrip("\n").split("\t") for line in open(path, encoding="utf-8-sig")]
        tube_keys = {norm_key(t) for t in TUBE}
        for i, row in enumerate(rows):
            header = [c.strip() for c in row]
            if tube_keys & {norm_key(c) for c in header}:
                break
        else:
            sys.exit(f"{path}: no column named one of {', '.join(TUBE)}")
        table = {}
        for row in rows[i + 1:]:
            record = dict(zip(header, (c.strip() for c in row)))
            tube = pick(record, *TUBE)
            if tube:
                table[tube] = record
        log.info("sample table %s: %d tubes", path, len(table))
        return table

    def taxon(self, tax_id: str) -> dict:
        if tax_id and tax_id not in self.taxa:
            self.taxa[tax_id] = (self.online and fetch_json(self.TAXONOMY_URL.format(tax_id))) or {}
        return self.taxa.get(tax_id, {})

    def copo(self, tube: str) -> dict:
        reply = fetch_json(self.COPO_URL.format(urllib.parse.quote(tube)))
        records = reply.get("data", reply) if isinstance(reply, dict) else reply
        for record in records if isinstance(records, list) else []:
            if isinstance(record, dict) and pick(record, *TUBE) in ("", tube):
                return record
        return {}

    def for_tube(self, tube: str, tax_id: str) -> Dict[str, str]:
        key = f"{tube}|{tax_id}"
        if key in self.cache:
            return self.cache[key]
        sources = [self.table.get(tube, {})]
        if self.online and tube and "," not in tube:
            if not (pick(sources[0], *TOLID) and pick(sources[0], *BIOSAMPLE)):
                sources.append(self.copo(tube))
            accession = next((pick(s, *BIOSAMPLE) for s in sources if pick(s, *BIOSAMPLE)), "")
            if accession:
                sample = fetch_json(self.BIOSAMPLES_URL.format(accession)) or {}
                sources.append({**sample.get("characteristics", {}),
                                "taxId": sample.get("taxId")})

        def first(names):
            return next((pick(s, *names) for s in sources if pick(s, *names)), "")

        info = {"tolid": first(TOLID), "biosample_accession": first(BIOSAMPLE),
                "sample_coordinator": first(COORDINATOR), "common_names": first(COMMON),
                "taxon_id": first(TAXON) or tax_id}
        taxon = self.taxon(info["taxon_id"])
        info["scientific_name"] = taxon.get("scientificName", "")
        info["common_names"] = info["common_names"] or taxon.get("commonName", "")
        missing = [k for k in ("tolid", "biosample_accession") if not info[k]]
        if missing and tube:
            log.warning("tube %s: no %s found (give a --samples table?)", tube, " or ".join(missing))
        self.cache[key] = info
        return info


# =============================================================================
# Files: folders, copies, conversions and md5 sums
# =============================================================================

@dataclass
class Config:
    basedir: Path
    dry_run: bool = False
    force_md5: bool = False
    threads: int = 4
    include_failed: bool = False
    fc_status: int = FLOWCELL_STATUS_FASTQ_READY
    hifi_fastq: bool = False
    purge_submitted: bool = False
    illumina_roots: List[str] = field(default_factory=lambda: list(ILLUMINA_ROOTS))
    ont_roots: List[str] = field(default_factory=lambda: list(ONT_ROOTS))
    revio_roots: List[str] = field(default_factory=lambda: list(REVIO_ROOTS))
    shorten_bin: Optional[str] = None
    samtools: Optional[str] = None
    gzip_cmd: str = "gzip -c"

    @property
    def project_root(self) -> Path:
        return self.basedir / PROJECT_DIR


def md5_path(path: Path) -> Path:
    return path.with_name(path.name + ".md5")


def read_md5(path: Path) -> Optional[str]:
    """First word of an md5 file, if it looks like an md5 sum."""
    try:
        word = path.read_text().split()[0]
    except (OSError, IndexError):
        return None
    return word.lower() if re.fullmatch(r"[0-9a-fA-F]{32}", word) else None


def md5_of(path: Path) -> str:
    digest = hashlib.md5()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(CHUNK), b""):
            digest.update(block)
    return digest.hexdigest()


def make_read_only(path: Path) -> None:
    mode = path.stat().st_mode
    path.chmod(mode & ~(stat.S_IWUSR | stat.S_IWGRP | stat.S_IWOTH))


def write_md5(data_file: Path, digest: str) -> None:
    """<file>.md5 in md5sum format, naming the new file name. Written last: its
    presence marks the data file as complete."""
    target = md5_path(data_file)
    if target.exists():
        target.chmod(0o644)
    target.write_text(f"{digest}  {data_file.name}\n")
    make_read_only(target)


def make_dir(path: Path, cfg: Config) -> None:
    """mkdir -p; new folders get mode 755 + sticky bit (as before)."""
    if path.is_dir():
        return
    if cfg.dry_run:
        log.info("[dry-run] mkdir %s", path)
        return
    missing = []
    p = path
    while not p.exists():
        missing.append(p)
        p = p.parent
    for d in reversed(missing):
        d.mkdir(exist_ok=True)
        d.chmod(0o755 | stat.S_ISVTX)


def finish(tmp: Path, dest: Path, source: Optional[Path] = None) -> None:
    """Move <dest>.partial into place, read-only, with the source's time stamp."""
    if source is not None:
        st = source.stat()
        os.utime(tmp, (st.st_atime, st.st_mtime))
    os.replace(tmp, dest)
    make_read_only(dest)


def existing_md5(dest: Path, cfg: Config, expected: Optional[str] = None) -> Optional[str]:
    """md5 of a file already in place, or None if it still has to be made.
    A file without .md5 (job killed between the two) is checked and completed."""
    if not dest.exists():
        return None
    known = read_md5(md5_path(dest))
    if known and not cfg.force_md5:
        log.info("already done: %s", dest)
        return known
    if cfg.dry_run:
        log.info("[dry-run] would compute md5 of %s", dest)
        return known
    log.info("computing md5 of %s", dest)
    digest = md5_of(dest)
    if expected and digest != expected:
        raise DataError(f"{dest}: md5 {digest} differs from the source's {expected}; "
                        f"delete it and run again")
    write_md5(dest, digest)
    return digest


def copy_data(src: Path, dest: Path, cfg: Config) -> Optional[str]:
    """Copy a data file under its new name, computing its md5 on the way.
    If the source has a .md5, the copy is checked against it."""
    expected = read_md5(md5_path(src))
    done = existing_md5(dest, cfg, expected)
    if done:
        return done
    if cfg.dry_run:
        log.info("[dry-run] copy %s -> %s", src, dest)
        return expected
    make_dir(dest.parent, cfg)
    log.info("copy %s -> %s", src, dest)
    tmp = dest.with_name(dest.name + ".partial")
    digest = hashlib.md5()
    with open(src, "rb") as fin, open(tmp, "wb") as fout:
        for block in iter(lambda: fin.read(CHUNK), b""):
            digest.update(block)
            fout.write(block)
    md5 = digest.hexdigest()
    if expected and md5 != expected:
        tmp.unlink()
        raise DataError(f"copy of {src} has md5 {md5}, but its .md5 says {expected}")
    finish(tmp, dest, src)
    write_md5(dest, md5)
    return md5


def copy_plain(src: Path, dest: Path, cfg: Config) -> None:
    """Copy a small companion file (.pbi, .crai, reports). Skipped if the same size exists."""
    if dest.exists() and dest.stat().st_size == src.stat().st_size:
        return
    if cfg.dry_run:
        log.info("[dry-run] copy %s -> %s", src, dest)
        return
    make_dir(dest.parent, cfg)
    if dest.exists():
        dest.chmod(0o644)
    tmp = dest.with_name(dest.name + ".partial")
    shutil.copyfile(src, tmp)
    finish(tmp, dest, src)


def copy_extras(src_dir: Path, patterns: List[str], dest_dir: Path, cfg: Config) -> None:
    """Copy files/folders matching patterns (run reports, QC) into dest_dir."""
    def excluded(name: str) -> bool:
        return any(fnmatch.fnmatch(name, p) for p in EXTRAS_EXCLUDE)

    for pattern in patterns:
        for item in sorted(src_dir.glob(pattern)):
            if excluded(item.name):
                continue
            if item.is_file():
                copy_plain(item, dest_dir / item.name, cfg)
            elif item.is_dir():
                for root, dirs, files in os.walk(item):
                    dirs[:] = [d for d in dirs if not excluded(d)]
                    rel = Path(root).relative_to(src_dir)
                    for name in files:
                        if not excluded(name):
                            copy_plain(Path(root) / name, dest_dir / rel / name, cfg)


def run_to_file(command: str, dest: Path, cfg: Config, stdin_file: Optional[Path] = None,
                expected_input_md5: Optional[str] = None) -> Optional[str]:
    """Run a shell pipeline and save its standard output as dest, computing the
    md5 of the result on the way. With stdin_file, that file is fed to the
    pipeline and its own md5 is checked against expected_input_md5 at the same
    time, so the source is read only once."""
    done = existing_md5(dest, cfg)
    if done:
        return done
    if cfg.dry_run:
        log.info("[dry-run] %s%s > %s", command, f" < {stdin_file}" if stdin_file else "", dest)
        return None
    make_dir(dest.parent, cfg)
    log.info("make %s: %s%s", dest, command, f" < {stdin_file}" if stdin_file else "")
    tmp = dest.with_name(dest.name + ".partial")
    out_md5, in_md5 = hashlib.md5(), hashlib.md5()
    feed_errors: List[BaseException] = []
    proc = subprocess.Popen(["bash", "-c", "set -o pipefail; " + command],
                            stdin=subprocess.PIPE if stdin_file else subprocess.DEVNULL,
                            stdout=subprocess.PIPE)

    def feed() -> None:
        try:
            with open(stdin_file, "rb") as fin:
                for block in iter(lambda: fin.read(CHUNK), b""):
                    in_md5.update(block)
                    proc.stdin.write(block)
        except BaseException as e:      # noqa: BLE001 - reported below
            feed_errors.append(e)
        finally:
            try:
                proc.stdin.close()
            except OSError:
                pass

    feeder = threading.Thread(target=feed, daemon=True) if stdin_file else None
    if feeder:
        feeder.start()
    with open(tmp, "wb") as fout:
        for block in iter(lambda: proc.stdout.read(CHUNK), b""):
            out_md5.update(block)
            fout.write(block)
    returncode = proc.wait()
    if feeder:
        feeder.join()
    problem = None
    if returncode != 0:
        problem = f"command failed (exit {returncode}): {command}"
    elif feed_errors:
        problem = f"reading {stdin_file} failed: {feed_errors[0]}"
    elif expected_input_md5 and in_md5.hexdigest() != expected_input_md5:
        problem = (f"{stdin_file} has md5 {in_md5.hexdigest()}, "
                   f"but its .md5 says {expected_input_md5}")
    if problem:
        tmp.unlink(missing_ok=True)
        raise DataError(problem)
    finish(tmp, dest, stdin_file)
    write_md5(dest, out_md5.hexdigest())
    return out_md5.hexdigest()


def fastq_from_bam_command(path: Path, cfg: Config) -> str:
    if not cfg.samtools:
        raise DataError("samtools not found (module load SAMtools)")
    return (f"{shlex.quote(cfg.samtools)} fastq -@ {cfg.threads} {shlex.quote(str(path))}"
            f" | {cfg.gzip_cmd}")


def remove_tree(path: Path, cfg: Config) -> None:
    if not path.exists():
        return
    if cfg.dry_run:
        log.info("[dry-run] would delete %s", path)
        return
    log.info("deleting %s", path)
    for root, dirs, files in os.walk(path):
        Path(root).chmod(0o755)
    shutil.rmtree(path)


# =============================================================================
# Run statistics from production report files
# =============================================================================

def grep_value(path: Path, label: str) -> Optional[str]:
    """Value after 'label:' in a text report, without thousands separators."""
    try:
        for line in path.read_text(errors="replace").splitlines():
            if line.strip().startswith(label):
                value = line.split(":", 1)[1].split()[0]
                return value.replace(",", "")
    except (OSError, IndexError):
        pass
    return None


def ont_stats(folder: Path, summary_csv: Optional[Path]) -> Tuple[str, str, int]:
    """(read N50, median read quality, yield >Q10 in bp) of an ONT run, where known."""
    n50, quality, q10_bp = "-", "-", 0
    nanostats = folder / "Nanoplot_seq_sum_tsv" / "NanoStats.txt"
    value = grep_value(nanostats, "Read length N50")
    if value:
        n50 = re.sub(r"\.0+$", "", value)
    value = grep_value(nanostats, "Median read quality")
    if value:
        quality = f"{float(value):.1f}"
    if summary_csv and summary_csv.exists():
        # MinKNOW summary: a "Sample details" line, then a header and a record
        lines = summary_csv.read_text(errors="replace").splitlines()
        for i, line in enumerate(lines):
            if "Sample details" in line and i + 2 < len(lines):
                record = dict(zip(lines[i + 1].split(","), lines[i + 2].split(",")))
                n50 = record.get("N50") or n50
                if record.get("median_q"):
                    quality = f"{float(record['median_q']):.1f}"
    ubam = folder / "Nanoplot_uBAM" / "NanoStats.txt"
    if ubam.exists():
        for line in ubam.read_text(errors="replace").splitlines():   # >Q10: 334 (85.5%) 67626.5Mb
            match = re.match(r"\s*>Q10:.*\s([\d.]+)Mb", line)
            if match:
                q10_bp = to_bp(match.group(1))
    return n50, quality, q10_bp


def pacbio_stats(cell_dir: Path, movie: str) -> Tuple[str, str, int]:
    """(HiFi read N50, median quality, HiFi yield in bp) from the cell's ccs_report.txt."""
    report = cell_dir / "statistics" / f"{movie}.ccs_report.txt"
    n50 = grep_value(report, "HiFi Read Length N50") or "-"
    quality = grep_value(report, "HiFi Read Quality (median)") or "-"
    yield_bp = grep_value(report, "HiFi Yield (bp)")
    return n50, quality, int(float(yield_bp)) if yield_bp else 0


# =============================================================================
# Per platform: find the data, copy it, return rows for the runs table
# =============================================================================

def run_row(lane: Lane, yield_bp: int, **files) -> Dict[str, str]:
    """One line of the runs table. Standard columns follow ERGA-submission's
    runs.tsv; ENA sample columns come from lane.ena (see SampleInfo)."""
    ena = lane.ena
    protocol = lane.protocol.replace(";", ",").replace(":", " ")
    row = {c: "-" for c in RUN_COLUMNS + EXTRA_COLUMNS}
    row.update(
        center="CNAG", scientific_name=ena.get("scientific_name") or lane.organism,
        tolid=ena.get("tolid"), common_names=ena.get("common_names"),
        biosample_accession=ena.get("biosample_accession"),
        sample_tube_or_well_id=lane.tube_id, sample_coordinator=ena.get("sample_coordinator"),
        recipe=RECIPE[lane.platform], aim="assembly", alt_assembly="no", alt_annotation="no",
        instrument=lane.model, library_name=lane.library, library_selection=lane.selection,
        library_strategy=lane.strategy,
        lib_attr=f"LIBRARY_CONSTRUCTION_PROTOCOL: {protocol}" if protocol else "",
        read_type=lane.ena_read_type, taxon_id=ena.get("taxon_id") or lane.tax_id,
        sex=lane.sex, lifestage=lane.lifestage, library_protocol=lane.protocol,
        read_length=lane.read_length, subproject=lane.sp.name,
        sample_barcode=lane.sample_barcode, sample_name=lane.sample_name,
        flowcell=lane.flowcell, lane=lane.lane, index=lane.index,
        **{"yield": str(yield_bp)})
    row.update(files)
    return {k: ("-" if v in (None, "") else one_line(v)) for k, v in row.items()}


def sync_illumina(lane: Lane, cfg: Config) -> List[Dict[str, str]]:
    """Paired FASTQ -> fastq/<base>.1|2.fastq.gz; or CRAM -> cram/<base>.cram (no conversion)."""
    stem = f"{lane.flowcell}_{lane.lane}_{lane.index}"
    for root in cfg.illumina_roots:
        folder = Path(root) / lane.flowcell / lane.lane / "fastq"
        r1, r2 = folder / f"{stem}_1.fastq.gz", folder / f"{stem}_2.fastq.gz"
        cram = folder / f"{stem}.cram"
        base = lane.base_name()
        out = lane.sample_path(cfg)
        if r1.exists() and r2.exists():
            m1 = copy_data(r1, out / "fastq" / f"{base}.1.fastq.gz", cfg)
            m2 = copy_data(r2, out / "fastq" / f"{base}.2.fastq.gz", cfg)
            return [run_row(lane, lane.yield_bp,
                            forward_file_name=f"{base}.1.fastq.gz", forward_file_md5=m1,
                            reverse_file_name=f"{base}.2.fastq.gz", reverse_file_md5=m2,
                            local_dir=str(out / "fastq"), source_file=str(r1))]
        if r1.exists() or r2.exists():
            raise DataError(f"only one mate of {stem} in {folder}")
        if cram.exists():
            dest = out / "cram" / f"{base}.cram"
            md5 = copy_data(cram, dest, cfg)
            for index_file in (Path(f"{cram}.crai"), cram.with_suffix(".crai")):
                if index_file.exists():
                    copy_plain(index_file, Path(f"{dest}.crai"), cfg)
                    break
            return [run_row(lane, lane.yield_bp, native_file_name=dest.name, native_file_md5=md5,
                            local_dir=str(dest.parent), source_file=str(cram))]
    raise DataError(f"no FASTQ or CRAM for {stem} under {', '.join(cfg.illumina_roots)}")


def ont_run_folders(cfg: Config, flowcell: str) -> List[Path]:
    folders = []
    for root in cfg.ont_roots:
        folders += [Path(p) for p in sorted(glob.glob(f"{root}/*{flowcell}*")) if os.path.isdir(p)]
    return folders


def walk_files(folder: Path, max_depth: int):
    """Files under folder, not descending into pod5/fast5 folders."""
    top = len(folder.parts)
    for root, dirs, files in os.walk(folder):
        depth = len(Path(root).parts) - top
        dirs[:] = [] if depth >= max_depth else [
            d for d in dirs if not re.match(r"(pod5|fast5)", d, re.I)]
        for name in files:
            yield Path(root) / name


def sync_ont(lane: Lane, cfg: Config) -> List[Dict[str, str]]:
    """Re-basecalled BAM/CRAM (preferred): copy it and make a FASTQ from it.
    Otherwise MinKNOW FASTQ(s): copy with shortened read headers."""
    folders = ont_run_folders(cfg, lane.flowcell)
    if not folders:
        raise DataError(f"no ONT run folder for {lane.flowcell} under {', '.join(cfg.ont_roots)}")
    out = lane.sample_path(cfg)
    rows = []

    basecalled = sorted(
        p for f in folders if "basecalling" in f.name.lower()
        for p in walk_files(f, 4)
        if p.suffix in (".bam", ".cram") and p.stat().st_size >= MIN_ONT_BASECALLED_BYTES)
    if basecalled:
        for n, src in enumerate(basecalled, 1):
            base = lane.base_name(run=n)
            kind = src.suffix.lstrip(".")                    # bam | cram
            dest = out / kind / f"{base}.{kind}"
            md5 = copy_data(src, dest, cfg)
            fastq = out / "fastq" / f"{base}.fastq.gz"
            fastq_md5 = run_to_file(fastq_from_bam_command(dest, cfg), fastq, cfg)
            copy_extras(src.parent, ONT_EXTRAS, out / "qc" / base, cfg)
            summary = next(iter(sorted(src.parent.glob("*_summary.csv"))), None)
            n50, quality, q10_bp = ont_stats(src.parent, summary)
            # yield: reads >Q10 from NanoPlot if there, else the LIMS yield split over the files
            yield_bp = q10_bp or lane.yield_bp // len(basecalled)
            # The BAM/CRAM is what goes to ENA (as before); the FASTQ made from it is listed too
            rows.append(run_row(lane, yield_bp, forward_file_name=dest.name,
                                forward_file_md5=md5, read_n50=n50, read_quality=quality,
                                fastq_file_name=fastq.name, fastq_file_md5=fastq_md5,
                                local_dir=str(dest.parent), source_file=str(src)))
        return rows

    pattern = re.compile(rf"^{re.escape(lane.flowcell)}_(\d+)_{re.escape(lane.index)}\.fastq\.gz$")
    fastqs: Dict[str, Tuple[str, Path]] = {}
    for f in folders:
        for p in walk_files(f, 2):
            match = pattern.match(p.name)
            if match and p.name not in fastqs:
                fastqs[p.name] = (match.group(1), p)
            elif match:
                log.warning("%s also found at %s; using %s", p.name, p, fastqs[p.name][1])
    if not fastqs:
        raise DataError(f"no BAM/CRAM or {lane.flowcell}_<run>_{lane.index}.fastq.gz "
                        f"in {', '.join(map(str, folders))}")
    if not cfg.shorten_bin:
        raise DataError(f"fastq_shorten_headers not found ({FASTQ_SHORTEN_HEADERS})")
    total_size = sum(p.stat().st_size for _, p in fastqs.values()) or 1
    for run, src in sorted(fastqs.values()):
        base = lane.base_name(run=run)
        dest = out / "fastq" / f"{base}.fastq.gz"
        command = (f"{shlex.quote(cfg.shorten_bin)} - -o - -f {ONT_HEADER_FIELDS} "
                   f"-t {cfg.threads}")
        md5 = run_to_file(command, dest, cfg, stdin_file=src,
                          expected_input_md5=read_md5(md5_path(src)))
        copy_extras(src.parent, ONT_EXTRAS, out / "qc" / base, cfg)
        n50, quality, _ = ont_stats(src.parent, src.parent / f"{lane.flowcell}_{run}_summary.csv")
        # The LIMS gives one yield per flowcell: split it over the run files by size
        yield_bp = lane.yield_bp * src.stat().st_size // total_size
        rows.append(run_row(lane, yield_bp, forward_file_name=dest.name, forward_file_md5=md5,
                            read_n50=n50, read_quality=quality,
                            local_dir=str(dest.parent), source_file=str(src)))
    return rows


def sync_pacbio(lane: Lane, cfg: Config) -> List[Dict[str, str]]:
    """HiFi BAM (+ .pbi) -> bam/<base>.bam; metadata and statistics -> qc/<base>/."""
    names = [f"{lane.flowcell}.hifi_reads.{lane.index}.bam", f"{lane.flowcell}.hifi_reads.bam"]
    src = None
    for name in names:
        for root in cfg.revio_roots:
            hits = glob.glob(f"{root}/*/*/hifi_reads/{name}") + glob.glob(f"{root}/*/hifi_reads/{name}")
            if hits:
                src = Path(sorted(hits)[0])
                break
        if src:
            break
    if src is None:
        raise DataError(f"no {' or '.join(names)} under {', '.join(cfg.revio_roots)}")
    multiplexed = src.name == names[0]
    cell_dir = src.parent.parent
    base = lane.base_name(with_index=False)          # <barcode>.<sample>.<sp>.<movie> (as before)
    out = lane.sample_path(cfg)
    dest = out / "bam" / f"{base}.bam"
    md5 = copy_data(src, dest, cfg)
    if Path(f"{src}.pbi").exists():
        copy_plain(Path(f"{src}.pbi"), Path(f"{dest}.pbi"), cfg)
    copy_extras(cell_dir, PACBIO_EXTRAS, out / "qc" / base, cfg)
    fastq_name = fastq_md5 = ""
    if cfg.hifi_fastq:
        fastq_name = f"{base}.fastq.gz"
        fastq_md5 = run_to_file(fastq_from_bam_command(dest, cfg), out / "fastq" / fastq_name, cfg)
    n50, quality, cell_yield = pacbio_stats(cell_dir, lane.flowcell)
    # ccs_report.txt describes the whole cell: for a barcoded sample use the LIMS yield
    yield_bp = lane.yield_bp if multiplexed else (cell_yield or lane.yield_bp)
    return [run_row(lane, yield_bp, forward_file_name=dest.name, forward_file_md5=md5,
                    read_n50=n50, read_quality=quality, fastq_file_name=fastq_name,
                    fastq_file_md5=fastq_md5, local_dir=str(dest.parent), source_file=str(src))]


SYNC = {"Illumina": sync_illumina, "ONT": sync_ont, "PacBio": sync_pacbio}


# =============================================================================
# Status table (one line per species and read type)
# =============================================================================

class StatusTable:
    def __init__(self):
        self.rows: Dict[Tuple[str, str], dict] = {}
        self.notes: Dict[str, List[str]] = {}

    def add(self, lane: Lane) -> None:
        key = (lane.organism, lane.read_type)
        row = self.rows.setdefault(key, {"yield": 0, "threshold": 0, "prep": False,
                                         "instrument": lane.model, "strategy": lane.strategy})
        row["yield"] += lane.yield_bp
        row["threshold"] = max(row["threshold"], lane.sp.threshold_bp)
        row["prep"] = row["prep"] or lane.sp.ready_for_sampleprep
        note = one_line(lane.sp.notes)
        notes = self.notes.setdefault(lane.organism, [])
        if note and note not in notes:
            notes.append(note)

    @staticmethod
    def status(row: dict) -> str:
        if row["yield"] > 0 and row["yield"] >= row["threshold"]:
            return "Done"
        if row["yield"] > 0:
            return "Sequencing"
        return "Prep" if row["prep"] else ""

    def write(self, path: Path) -> None:
        with open(path, "w") as fh:
            fh.write("\t".join(STATUS_COLUMNS) + "\n")
            for (organism, _read_type), row in sorted(self.rows.items()):
                fh.write("\t".join(["CNAG", organism, "", STATUS_RECIPE, row["instrument"],
                                    row["strategy"], self.status(row),
                                    "; ".join(self.notes.get(organism, []))]) + "\n")


# =============================================================================
# Main work: one process handles the selected subprojects one after the other
# =============================================================================

def process(lims: Lims, subprojects: List[Subproject], cfg: Config, args,
            runs_file: Path, status_file: Path) -> int:
    samples = SampleInfo(args.samples, online=not args.offline)
    status = StatusTable()
    errors: List[str] = []
    copied = 0
    with open(runs_file, "w") as runs:
        runs.write("\t".join(RUN_COLUMNS + EXTRA_COLUMNS) + "\n")
        for sp in subprojects:
            log.info("=== %s (%s, %s)", sp.name, sp.study_name or "no study", sp.application)
            if args.dtr and not re.search(r"Hi-?C", sp.application, re.I) \
                    and not sp.data_transfer_ready:
                log.info("%s: data transfer not ready in the LIMS, skipped", sp.name)
                continue
            for lane in lanes_of(lims, sp, cfg):
                where = f"{sp.name} {lane.flowcell} {lane.lane} {lane.index}"
                status.add(lane)
                lane.ena = samples.for_tube(lane.tube_id, lane.tax_id)
                if (lane.species_path(cfg) / "bioproject.txt").exists():
                    # species submitted to ENA: local data are no longer kept
                    if cfg.purge_submitted:
                        remove_tree(lane.sample_path(cfg), cfg)
                    else:
                        log.info("%s: bioproject.txt present, not copying", where)
                    continue
                try:
                    rows = SYNC[lane.platform](lane, cfg)
                except (DataError, OSError, subprocess.SubprocessError) as e:
                    log.error("%s: %s", where, e)
                    errors.append(f"{where}: {e}")
                    continue
                for row in rows:
                    if int(row["yield"]) <= 0:
                        log.warning("%s: %s has no yield, left out of the runs table",
                                    where, row["forward_file_name"])
                        continue
                    runs.write("\t".join(row[c] for c in RUN_COLUMNS + EXTRA_COLUMNS) + "\n")
                    copied += 1
    status.write(status_file)
    log.info("wrote %s (%d rows) and %s", runs_file, copied, status_file)
    if errors:
        log.error("%d problem(s):\n  %s", len(errors), "\n  ".join(errors))
    return 1 if errors else 0


def update_tracker(args, runs_file: Path, status_file: Path, work_dir: Path) -> None:
    """Load the tables into the BGE/CBP tracking database (perl loaders)."""
    for name in ("bge", "cbp"):
        if not getattr(args, name):
            continue
        conf = TRACKER_CONF[name]
        for loader, table in (("update_runs.pl", runs_file), ("update_status.pl", status_file)):
            command = (f"module load Perl; {ERGA_SCRIPTS}/{loader} -c {shlex.quote(conf)} "
                       f"-f {shlex.quote(str(table))}")
            if args.dry_run:
                log.info("[dry-run] (cd %s; %s)", work_dir, command)
                continue
            log.info("running %s for %s", loader, name.upper())
            result = subprocess.run(["bash", "-lc", command], cwd=work_dir)
            if result.returncode:
                log.error("%s exited with %d", loader, result.returncode)


# =============================================================================
# SLURM: one job per study
# =============================================================================

def child_options(args, out_dir: Path, tag: str) -> List[str]:
    """Options repeated for each job (everything except the selection)."""
    opts = ["--conf", args.conf, "--basedir", args.basedir, "--out-dir", str(out_dir),
            "--tag", tag, "--fc-status", str(args.fc_status)]
    if args.samples:
        opts += ["--samples", os.path.abspath(args.samples)]
    for flag, on in (("--bge", args.bge), ("--cbp", args.cbp), ("--no-dtr", not args.dtr),
                     ("--include-failed", args.include_failed), ("--md5", args.md5),
                     ("--hifi-fastq", args.hifi_fastq), ("--load-tracker", args.load_tracker),
                     ("--offline", args.offline),
                     ("--purge-submitted", args.purge_submitted), ("-v", args.verbose)):
        if on:
            opts.append(flag)
    for option, roots, default in (("--illumina-root", args.illumina_root, ILLUMINA_ROOTS),
                                   ("--ont-root", args.ont_root, ONT_ROOTS),
                                   ("--revio-root", args.revio_root, REVIO_ROOTS)):
        if roots != default:
            for r in roots:
                opts += [option, r]
    return opts


def submit(subprojects: List[Subproject], args, out_dir: Path, tag: str) -> int:
    """Write one sbatch script per study (or per subproject without a study,
    or per subproject when subprojects were named) and submit it."""
    jobs: Dict[str, List[str]] = {}
    named = args.subproject or args.subproject_name
    for sp in subprojects:
        if sp.study_id and not named:
            jobs.setdefault(f"study{sp.study_id}", ["--study", str(sp.study_id)])
        else:
            jobs.setdefault(f"subproject{sp.id}", ["--subproject", str(sp.id)])
    job_dir = out_dir / "slurm"
    job_dir.mkdir(parents=True, exist_ok=True)
    script = os.path.abspath(__file__)
    for label, selection in jobs.items():
        command = [sys.executable, script, *selection,
                   *child_options(args, out_dir, f"{tag}.{label}")]
        text = "\n".join([
            "#!/bin/bash",
            f"#SBATCH --job-name=copy_{label}",
            f"#SBATCH --account={args.account}",
            f"#SBATCH --partition={args.partition}",
            f"#SBATCH --time={args.time}",
            f"#SBATCH --cpus-per-task={args.cpus}",
            f"#SBATCH --mem={args.mem}",
            f"#SBATCH --output={job_dir}/copy_{label}.%j.log",
            "set -eo pipefail",
            f"module load {SLURM_MODULES}",
            " ".join(shlex.quote(c) for c in command),
            ""])
        path = job_dir / f"copy_{tag}.{label}.sbatch"
        path.write_text(text)
        if args.dry_run:
            log.info("[dry-run] would submit %s:\n%s", path, text)
            continue
        result = subprocess.run(["sbatch", "--parsable", str(path)],
                                capture_output=True, text=True)
        if result.returncode:
            log.error("sbatch %s failed: %s", path, result.stderr.strip())
            return 1
        log.info("submitted %s as job %s", path.name, result.stdout.strip())
    log.info("%d job(s); logs in %s", len(jobs), job_dir)
    return 0


# =============================================================================
# Command line
# =============================================================================

def parse_args(argv=None):
    p = argparse.ArgumentParser(
        description="Copy CNAG production sequencing data (Illumina, ONT, PacBio) listed "
                    "in the LIMS into <basedir>/by_project/, and write runs/status tables.",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""examples:
  # all AAT subprojects, one SLURM job per study (replaces lims_sync_studies.pl)
  cnag_copy_data.py --submit
  # BGE subprojects, then load the tables into the BGE tracker
  cnag_copy_data.py --bge --submit
  # see what would be done for one species, without copying anything
  cnag_copy_data.py --study-name "Spauligodon cabrerae" --dry-run
  # one subproject, run here (inside an interactive or batch job)
  cnag_copy_data.py --subproject-name PASCUALJUA_03
""")
    sel = p.add_argument_group("what to copy (filters combine)")
    sel.add_argument("--study", type=int, help="LIMS study id (all its subprojects)")
    sel.add_argument("--study-name", help="LIMS study name, e.g. the species")
    sel.add_argument("--subproject", type=int, action="append",
                     help="LIMS subproject id (repeatable)")
    sel.add_argument("--subproject-name", help="LIMS subproject name, e.g. PASCUALJUA_03")
    sel.add_argument("--project", type=int, help="LIMS project id")
    sel.add_argument("--bge", action="store_true",
                     help="BGE project (tables go to <basedir>/run_info/in)")
    sel.add_argument("--cbp", action="store_true", help="CBP project; as --bge")
    sel.add_argument("--team", type=int, default=AAT_TEAM,
                     help=f"LIMS analysis team (default {AAT_TEAM} = AAT; 0 = any). "
                          "Ignored when a study or subproject is named")
    sel.add_argument("--open", action="store_true", help="only open subprojects")

    beh = p.add_argument_group("behaviour")
    beh.add_argument("--submit", action="store_true",
                     help="submit one SLURM job per study instead of copying here")
    beh.add_argument("-n", "--dry-run", action="store_true",
                     help="show what would be copied; change nothing")
    beh.add_argument("--no-dtr", dest="dtr", action="store_false",
                     help="also copy subprojects not marked 'data transfer ready'")
    beh.add_argument("--include-failed", action="store_true",
                     help="also copy lanes marked failed in the LIMS")
    beh.add_argument("--fc-status", type=int, default=FLOWCELL_STATUS_FASTQ_READY,
                     help="Illumina flowcell status meaning FASTQs are ready (default 7)")
    beh.add_argument("--md5", action="store_true",
                     help="recompute md5 sums of files already copied")
    beh.add_argument("--hifi-fastq", action="store_true",
                     help="also make a FASTQ from PacBio HiFi BAMs")
    beh.add_argument("--samples", metavar="TSV",
                     help="sample table with ENA details per tube (columns such as Primary "
                          "Material Barcode, TolID, Taxon ID, AccNo_Biosample); used before "
                          "the online lookups")
    beh.add_argument("--offline", action="store_true",
                     help="no COPO / BioSamples / ENA taxonomy lookups")
    beh.add_argument("--load-tracker", action="store_true",
                     help="with --bge/--cbp: load the tables into the GTC tracker "
                          "(update_runs.pl / update_status.pl)")
    beh.add_argument("--purge-submitted", action="store_true",
                     help="delete local copies of species whose folder has bioproject.txt "
                          "(default: just skip them)")
    beh.add_argument("-t", "--threads", type=int,
                     help="threads for compression (default: SLURM_CPUS_PER_TASK or 4)")
    beh.add_argument("-v", "--verbose", action="store_true")

    loc = p.add_argument_group("locations")
    loc.add_argument("--conf", default=LIMS_CONF, help=f"LIMS credentials (default {LIMS_CONF})")
    loc.add_argument("--basedir", default=BASEDIR, help=f"default {BASEDIR}")
    loc.add_argument("--out-dir", help="where the runs/status tables go (default: current "
                                       "folder, or <basedir>/run_info/in with --bge/--cbp)")
    loc.add_argument("--tag", help="table name tag (default: date_time)")
    loc.add_argument("--illumina-root", action="append", help="replaces the default list")
    loc.add_argument("--ont-root", action="append", help="replaces the default list")
    loc.add_argument("--revio-root", action="append", help="replaces the default list")

    slurm = p.add_argument_group("SLURM (with --submit)")
    slurm.add_argument("--account", default=SLURM_ACCOUNT)
    slurm.add_argument("--partition", default=SLURM_PARTITION)
    slurm.add_argument("--time", default=SLURM_TIME)
    slurm.add_argument("--cpus", type=int, default=SLURM_CPUS)
    slurm.add_argument("--mem", default=SLURM_MEM)

    args = p.parse_args(argv)
    args.illumina_root = args.illumina_root or list(ILLUMINA_ROOTS)
    args.ont_root = args.ont_root or list(ONT_ROOTS)
    args.revio_root = args.revio_root or list(REVIO_ROOTS)
    if args.bge and args.cbp:
        p.error("--bge and --cbp exclude each other")
    return args


def main(argv=None) -> int:
    args = parse_args(argv)
    logging.basicConfig(level=logging.DEBUG if args.verbose else logging.INFO,
                        format="%(asctime)s %(levelname)-7s %(message)s", datefmt="%H:%M:%S")

    basedir = Path(args.basedir)
    project_db = args.bge or args.cbp
    out_dir = Path(args.out_dir or (basedir / "run_info" / "in" if project_db else os.getcwd()))
    out_dir = out_dir.resolve()
    tag = args.tag or datetime.now().strftime("%Y%m%d_%H%M%S")

    lims = Lims(args.conf)
    subprojects = find_subprojects(lims, args)
    if not subprojects:
        log.warning("nothing selected")
        return 0
    if not args.dry_run:
        out_dir.mkdir(parents=True, exist_ok=True)
    if args.submit:
        if args.dry_run:
            out_dir.mkdir(parents=True, exist_ok=True)
        return submit(subprojects, args, out_dir, tag)

    if "SLURM_JOB_ID" not in os.environ and not args.dry_run:
        log.warning("not inside a SLURM job: large copies belong in a job (use --submit)")
    threads = args.threads or int(os.environ.get("SLURM_CPUS_PER_TASK", 4))
    cfg = Config(basedir=basedir, dry_run=args.dry_run, force_md5=args.md5, threads=threads,
                 include_failed=args.include_failed, fc_status=args.fc_status,
                 hifi_fastq=args.hifi_fastq, purge_submitted=args.purge_submitted,
                 illumina_roots=args.illumina_root, ont_roots=args.ont_root,
                 revio_roots=args.revio_root,
                 shorten_bin=which(FASTQ_SHORTEN_HEADERS), samtools=which("samtools"),
                 gzip_cmd=f"pigz -c -p {threads}" if which("pigz") else "gzip -c")

    if args.dry_run:
        out_dir = Path(os.environ.get("TMPDIR", "/tmp"))
        log.info("[dry-run] tables are written to %s", out_dir)
    runs_file = out_dir / f"AAT_runs_{tag}.tsv"
    status_file = out_dir / f"AAT_status_{tag}.tsv"
    result = process(lims, subprojects, cfg, args, runs_file, status_file)
    if project_db and args.load_tracker:
        update_tracker(args, runs_file, status_file, basedir / "run_info" / "out")
    return result


if __name__ == "__main__":
    sys.exit(main())
