# cnag_copy_data

`cnag_copy_data.py` copies CNAG production sequencing data (Illumina, ONT and PacBio) for
AAT projects into per-project folders. It also writes a runs table for the ENA submission.
It replaces `lims_sync_studies.pl` and `lims_aat_runs_sync_v14.pl`.

It is a single Python file. It needs Python ≥ 3.9 and only the standard library, plus
`samtools`, `fastq_shorten_headers` and (optionally) `pigz`.

## Quick start (CNAG cluster)

```bash
cd /home/groups/assembly/talioto/repos/scripts/cnag_copy_data
```

Check what would be copied for one species (fast, changes nothing; fine on the login node):

```bash
python3 cnag_copy_data.py --study-name "Spauligodon cabrerae" --dry-run
```

Copy all AAT subprojects, with one SLURM job per LIMS study (this replaces `lims_sync_studies.pl`):

```bash
python3 cnag_copy_data.py --submit
```

Copy one subproject from inside an interactive node (e.g. `interactive8`):

```bash
module load SAMtools; python3 cnag_copy_data.py --subproject-name PASCUALJUA_03
```

The job scripts and their logs are written to `<out-dir>/slurm/`. A job script can be resubmitted as it is.

## What it does

For each selected LIMS subproject:

1. **LIMS.** It reads subproject → flowcell lanes → sample, primary material (tube),
   flowcell (machine, read length) → library (prep protocol).
2. **Finds the data:**

   | Platform | Where | Files |
   |---|---|---|
   | Illumina | `/scratch_isilon/groups/pbt/production/fastq/<flowcell>/<lane>/fastq/` | `<flowcell>_<lane>_<index>_1/2.fastq.gz`, else `<flowcell>_<lane>_<index>.cram` |
   | ONT | `/scratch_isilon/groups/pbt/data/project/production/promethion0[1-4]/Runs/*<flowcell>*/` (and gridion01) | re-basecalled `*.bam`/`*.cram` ≥ 10 GB in a `*basecalling*` folder; otherwise `<flowcell>_<run>_<index>.fastq.gz` |
   | PacBio | `/production/revio01/Runs/<run>/<cell>/hifi_reads/` | `<movie>.hifi_reads.<barcode>.bam` (or `<movie>.hifi_reads.bam`) |

3. **Copies** everything into `by_project`, under the new name. Nothing goes into `copy/`
   and no symlinks are made:

   ```
   <basedir>/by_project/<PROJECT>_<Species>/<ReadType>_<Tube>_<Sample>/
       fastq/  <barcode>.<sample>.<subproject>.<flowcell>.<lane|run>.<index>[.1|.2].fastq.gz (+ .md5)
       bam/    ... .bam (+ .md5, .bam.pbi)
       cram/   ... .cram (+ .md5, .cram.crai)
       qc/<file base name>/   RunInfo, qc_plots, Nanoplot_*, *_summary.csv, report_* | metadata, statistics
   ```
   `<basedir>` is `/scratch_isilon/groups/assembly/data/production` by default.

   | Data | What happens |
   |---|---|
   | Illumina FASTQ | copied; `.md5` rewritten with the new file name |
   | Illumina CRAM | copied as is (no conversion), with `.crai` |
   | ONT FASTQ | read headers cut to 2 fields with `/groups/assembly/software/bin/fastq_shorten_headers`; md5 **recomputed** for the new file |
   | ONT BAM/CRAM | copied, and a FASTQ is made from it (`samtools fastq`) with its own md5 |
   | PacBio HiFi BAM | copied with `.pbi` (FASTQ only with `--hifi-fastq`) |

   If the production `.md5` exists, every copy or conversion is checked against it. For a
   conversion, the source is checked while it is being read, so it is read only once.

4. **Writes tables** to the current folder (or `<basedir>/run_info/in` with `--bge`/`--cbp`):
   - `AAT_runs_<tag>.tsv`: one line per data file, in the input format of
     ERGA-submission's `get_ENA_xml_files.py` (see below).
   - `AAT_status_<tag>.tsv`: one line per species and read type (Prep / Sequencing / Done).
     With `--bge` or `--cbp` plus `--load-tracker`, both tables are loaded into the GTC
     tracker with `update_runs.pl` / `update_status.pl`.

### Skipped on purpose

- Subprojects not marked *data transfer ready* (except Hi-C). Use `--no-dtr` to include them.
- Lanes marked *failed* in the LIMS. Use `--include-failed` to include them.
- Illumina flowcells whose status is not 7 (FASTQs not available yet).
- Species whose `by_project/<PROJECT>_<Species>/` folder has a `bioproject.txt` (already
  submitted). `--purge-submitted` also deletes their local copies.

## The runs table and ENA

The first 27 columns are the ERGA-submission `runs.tsv` columns. The script fills as many
of them as it can:

| Column | Source |
|---|---|
| `scientific_name` | ENA taxonomy name for the LIMS organism's taxon id (else the LIMS name) |
| `tolid`, `biosample_accession`, `sample_coordinator`, `common_names` | `--samples` table → COPO (by tube id) → BioSamples (by accession) → ENA taxonomy (common name) |
| `sample_tube_or_well_id` | LIMS primary material barcode (for a pool: those of its samples) |
| `instrument`, `library_name`, `library_strategy`, `library_selection` | LIMS (selection is `PolyA` for mRNA applications, else `RANDOM`) |
| `lib_attr` | `LIBRARY_CONSTRUCTION_PROTOCOL: <LIMS sample prep protocol>`; `submit_metadata.sh` overwrites it for Hi-C |
| `yield` | Illumina: LIMS (read pairs for RNA-Seq); ONT: NanoPlot >Q10 bases for BAMs, else LIMS; PacBio: `ccs_report.txt`, but LIMS for barcoded cells |
| `read_n50`, `read_quality` | NanoPlot / MinKNOW `*_summary.csv` (ONT), `ccs_report.txt` (PacBio) |
| md5 columns | from the copy |

Extra columns follow. `get_ENA_xml_files.py` ignores them, except `read_type`, which it uses:
`read_type` (ONT / Illumina / Hi-C / Hifi), `taxon_id`, `sex`, `lifestage`,
`library_protocol`, `read_length`, `subproject`, `sample_barcode`, `sample_name`, `flowcell`,
`lane`, `index`, `fastq_file_name`/`fastq_file_md5` (the FASTQ made from an ONT BAM),
`local_dir` and `source_file`.

The tolid and BioSample accession are not in the LIMS. When COPO does not know a tube (or is
down), give a sample table with `--samples`. It is a TSV with a tube column
(`Primary Material Barcode`, `TUBE_OR_WELL_ID` or `sample_tube_or_well_id`) and any of
`TolID`, `AccNo_Biosample`, `Taxon ID`, `common_name`, `sample_coordinator`. The ERGA
"Table S" sample sheets work as they are. Use `--offline` to skip the web lookups.

## Restarting and SLURM

- A file is **done** when its `.md5` exists. Data are written to `<file>.partial` and renamed
  only once complete and checked. A killed job therefore never leaves a half file under the
  final name: just run the same command again. A rerun skips what is done and produces the
  same tables.
- `--submit` writes one sbatch script per LIMS study, or per subproject when you named
  subprojects. It submits with `--account sa_assembly -p research -t 12:00:00 -c 8 --mem 16G`.
  Change these with `--account`, `--partition`, `--time`, `--cpus` and `--mem`; use
  `--partition research_long` for jobs over 12 h. Because jobs restart cleanly,
  `research_spec` is also an option.
- Compression and conversion use `$SLURM_CPUS_PER_TASK` threads (or `-t`).
- Temporary data never go to `$TMPDIR`: `.partial` files sit next to their destination.
- Don't run two jobs on the same study at the same time.

## Options

`python3 cnag_copy_data.py --help` lists them all. The most used:

| Option | Meaning |
|---|---|
| `--study ID`, `--study-name NAME` | one LIMS study (all its subprojects, whatever the team) |
| `--subproject ID`, `--subproject-name NAME` | one subproject |
| `--project ID`, `--bge`, `--cbp` | LIMS project filter |
| `--team N` | analysis team when no study/subproject is named (default 6 = AAT; 0 = any) |
| `--submit` | one SLURM job per study |
| `-n`, `--dry-run` | print what would happen; change nothing |
| `--samples TSV` | ENA sample details per tube |
| `--md5` | recompute md5 sums of files already copied |
| `--basedir DIR`, `--out-dir DIR`, `--tag TAG` | where data and tables go |

Paths, the ONT extras list, SLURM defaults and other conventions are constants at the top
of the script.

## Changes from the perl scripts

Asked for:
- Everything is copied into `by_project/` (was `byproject/` with symlinks into `copy/`).
  Nothing goes to `copy/`.
- ONT FASTQ headers are shortened with `fastq_shorten_headers` (was a perl loop), with the md5 recomputed.
- Illumina CRAM is copied without making FASTQs. ONT BAM/CRAM is copied and a FASTQ made.
- Associated files (md5, `.pbi`, `.crai`, run reports and QC) are copied too.
- Illumina data come from `/scratch_isilon/groups/pbt/production/fastq`; ONT runs are
  searched on all four PromethIONs.

Bugs fixed:
- **Failed lanes were never skipped.** The pass/fail id was read as `''` from
  `/passfail/2/`, so failed lanes were copied.
- An interrupted copy or header conversion left a partial file that later runs took as
  complete. Writes now go through `.partial` and are checked against the production md5.
- Copied `.md5` files named the original file, so `md5sum -c` failed after renaming.
- Values leaked from one lane or run to the next: md5, library strategy, N50 and quality.
  For example, an ONT row could carry the previous run's md5.
- Illumina rows had 25 columns under a 27-column header.
- When a flowcell had several ONT FASTQs, each row repeated the whole flowcell yield. The
  yield is now split by file size.
- ONT BAM rows got yield 0 (and were dropped) when there was no NanoPlot report. They now
  fall back to the LIMS yield.
- PacBio barcoded samples were given the yield of the whole SMRT cell.
- `find` returning several BAMs was treated as one path.
- Status notes were stored under the study name but looked up by organism, so they could be lost.
- A species with no yield and threshold 0 was reported as "Done".
- PacBio RNA had library strategy `WGS`. mRNA libraries are now `PolyA`, not `RANDOM`.
- One error (e.g. a missing file) stopped the whole run. Now the error is logged, the other
  lanes go on, and the exit code is 1.
- The LIMS API key was in every URL (and so in logs). It is now sent in a header.
- `remove_broken_links.sh` is no longer needed (there are no links).

Other changes:
- Loading the GTC tracker is opt-in (`--load-tracker`).

## Tests

```bash
python3 tests/test_cnag_copy_data.py
```

The tests run the whole script against a fake LIMS and fake production folders in a
temporary folder. They cover all platforms, md5 checks, restarts, dry run, `--samples`,
`bioproject.txt` and `--submit`. They need `samtools` and `fastq_shorten_headers`; set
`FASTQ_SHORTEN_HEADERS=/path/to/binary` if it is not on `PATH`.
