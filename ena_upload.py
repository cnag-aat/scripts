#!/usr/bin/env python3
"""
ena_upload.py - robust, resumable, parallel upload of a directory of sequencing
reads (*.fastq.gz / *.fq.gz / *.bam / *.cram) to an ENA Webin upload area.

For every file it:
  1. uses <file>.md5 if it exists (and is not older than the file); otherwise
     computes the md5, writes <file>.md5, and checks integrity in the same pass:
     FASTQ.gz is fully decompressed and checked for 4-line record structure.
     BAM/CRAM (e.g. PacBio HiFi BAMs) get `samtools quickcheck` when samtools is
     on PATH. --verify-md5 recomputes even when a .md5 exists.
  2. for ONT FASTQ only (read IDs are UUIDs): checks that every header line is
     <= 256 characters (ENA's read-name limit; counted on the whole line incl.
     '@', the strictest reading). If any is longer, runs fastq_shorten_headers
     (keeps the first --keep-fields fields), validates the result (same read
     count, every header within the limit) and swaps it in;
     the original is kept under original_headers/ (see --discard-original).
     Illumina FASTQ, BAM and CRAM headers are left alone.
  3. uploads the file (lftp FTP, or Aspera ascp with --method ascp). Interrupted
     or stalled transfers are retried and resumed. The upload is verified by
     comparing the remote size with the local size, then comparing the first and
     last 1 MiB of the remote copy with the local file.

Everything is checkpointed in <dir>/.ena_upload/, so a run that is killed (for
example by a SLURM time limit) can simply be resubmitted. Files already prepared
are not re-hashed. Partial remote files from an earlier run are resumed. Files
already uploaded and verified are skipped. The exit status is 0 only when every
file is uploaded and verified, so a wrapper can resubmit until it succeeds.

Credentials (highest priority first):
  --user / --password / --password-file
  environment: ENA_WEBIN_USER, ENA_WEBIN_PASSWORD
  config file: --config FILE, else ~/.ena_webin.conf if it exists. Format:
      user = Webin-12345
      password = secret
      # optional: host, aspera_host, remote_dir, method
  Keep the config file private: chmod 600 ~/.ena_webin.conf
  The password is never put on a command line (lftp reads it from stdin;
  ascp reads it from ASPERA_SCP_PASS).

Example (SLURM):
  sbatch -c 8 --mem 4G -t 24:00:00 --wrap "ena_upload.py -j 4 reads/ont"
"""

import argparse
import fcntl
import gzip
import hashlib
import json
import logging
import os
import re
import shutil
import signal
import stat
import subprocess
import sys
import tempfile
import threading
import time
from concurrent.futures import ThreadPoolExecutor, as_completed

VERSION = "1.0"
STATE_DIR = ".ena_upload"
ORIG_DIR = "original_headers"
CHUNK = 8 << 20
SPOT = 1 << 20  # bytes compared at each end of the remote file
FASTQ_SUFFIXES = (".fastq.gz", ".fq.gz")
OTHER_SUFFIXES = (".bam", ".cram")
UUID_RE = re.compile(rb"^@[0-9a-fA-F]{8}-[0-9a-fA-F]{4}-[0-9a-fA-F]{4}-[0-9a-fA-F]{4}-[0-9a-fA-F]{12}(\s|$)")

log = logging.getLogger("ena_upload")
STOP = threading.Event()
_children = set()
_children_lock = threading.Lock()


class Stopped(Exception):
    pass


class FileError(Exception):
    """Unrecoverable problem with one file (others continue)."""


# --------------------------------------------------------------------------
# subprocess helpers (children run in their own process group so that a
# timeout or SIGTERM can kill whole pipelines)
# --------------------------------------------------------------------------

def popen(cmd, **kw):
    if STOP.is_set():
        raise Stopped()
    p = subprocess.Popen(cmd, start_new_session=True, **kw)
    with _children_lock:
        _children.add(p)
    return p


def reap(p):
    with _children_lock:
        _children.discard(p)


def killpg(p):
    try:
        os.killpg(p.pid, signal.SIGTERM)
    except (ProcessLookupError, PermissionError):
        pass
    try:
        p.wait(10)
    except subprocess.TimeoutExpired:
        try:
            os.killpg(p.pid, signal.SIGKILL)
        except (ProcessLookupError, PermissionError):
            pass
        p.wait()


def run(cmd, input=None, timeout=None, env=None):
    """Run cmd, return (rc, stdout, stderr) as text; rc=None on timeout."""
    p = popen(cmd, stdin=subprocess.PIPE if input is not None else subprocess.DEVNULL,
              stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, env=env)
    try:
        out, err = p.communicate(input, timeout=timeout)
        rc = p.returncode
    except subprocess.TimeoutExpired:
        killpg(p)
        out, err = p.communicate()
        rc = None
    finally:
        reap(p)
    if STOP.is_set():
        raise Stopped()
    return rc, out, err


def sleep(seconds):
    if STOP.wait(seconds):
        raise Stopped()


def on_signal(signum, frame):
    if not STOP.is_set():
        log.warning("received signal %d: stopping; state is saved, rerun to resume", signum)
    STOP.set()
    with _children_lock:
        kids = list(_children)
    for p in kids:
        try:
            os.killpg(p.pid, signal.SIGTERM)
        except (ProcessLookupError, PermissionError):
            pass


# --------------------------------------------------------------------------
# state (one JSON file per data file, written atomically)
# --------------------------------------------------------------------------

def atomic_write(path, text, mode=0o644):
    d = os.path.dirname(path) or "."
    fd, tmp = tempfile.mkstemp(dir=d, prefix=".tmp.")
    try:
        with os.fdopen(fd, "w") as f:
            f.write(text)
            f.flush()
            os.fsync(f.fileno())
        os.chmod(tmp, mode)
        os.replace(tmp, path)
    except BaseException:
        try:
            os.unlink(tmp)
        except FileNotFoundError:
            pass
        raise


class State:
    def __init__(self, sdir, name):
        self.path = os.path.join(sdir, name + ".json")
        try:
            with open(self.path) as f:
                self.d = json.load(f)
        except (FileNotFoundError, ValueError):
            self.d = {}

    def get(self, k, default=None):
        return self.d.get(k, default)

    def update(self, **kw):
        self.d.update(kw)
        atomic_write(self.path, json.dumps(self.d, indent=1, sort_keys=True) + "\n")


# --------------------------------------------------------------------------
# configuration / credentials
# --------------------------------------------------------------------------

def read_config(path, required):
    conf = {}
    if not path:
        return conf
    path = os.path.expanduser(path)
    if not os.path.exists(path):
        if required:
            sys.exit(f"error: config file {path} not found")
        return conf
    mode = os.stat(path).st_mode
    if mode & (stat.S_IRWXG | stat.S_IRWXO):
        log.warning("config %s is readable by group/others; run: chmod 600 %s", path, path)
    with open(path) as f:
        for n, line in enumerate(f, 1):
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            if "=" not in line:
                sys.exit(f"error: {path}:{n}: expected 'key = value'")
            k, v = line.split("=", 1)
            v = v.strip()
            if len(v) >= 2 and v[0] == v[-1] and v[0] in "'\"":
                v = v[1:-1]
            conf[k.strip().lower()] = v
    return conf


def lftp_quote(s):
    return '"' + s.replace("\\", "\\\\").replace('"', '\\"') + '"'


# --------------------------------------------------------------------------
# preparation: md5 + integrity + ONT header check/fix
# --------------------------------------------------------------------------

AWK_FASTQ = r"""
NR%4==1 { n++; if (substr($0,1,1) != "@") fmt++; if (chk && length($0) > maxlen) bad++; next }
NR%4==2 { L = length($0); next }
NR%4==3 { if (substr($0,1,1) != "+") fmt++; next }
NR%4==0 { if (length($0) != L) fmt++ }
END { print n+0, bad+0, fmt+0, NR%4 }
"""


def detect_ont(path):
    try:
        with gzip.open(path, "rb") as f:
            first = f.readline()
    except (OSError, EOFError) as e:
        raise FileError(f"cannot read gzip header: {e}")
    return bool(UUID_RE.match(first))


def scan(path, cfg, fastq, check_headers):
    """Read the file once: md5 of the raw bytes, and (for FASTQ) decompress
    through pigz|awk to validate records and count over-long headers.
    Returns dict(md5, size, reads, bad_headers)."""
    md5 = hashlib.md5()
    size = 0
    procs = []
    errf = tempfile.TemporaryFile(mode="w+")
    validate = fastq and (cfg.validate or check_headers)
    try:
        if validate:
            dec = popen([cfg.gunzip[0], "-dc"] + cfg.gunzip[1:], stdin=subprocess.PIPE,
                        stdout=subprocess.PIPE, stderr=errf)
            awk = popen(["awk", "-v", f"chk={int(check_headers)}", "-v", f"maxlen={cfg.max_header_len}", AWK_FASTQ],
                        stdin=dec.stdout, stdout=subprocess.PIPE, stderr=errf,
                        env=dict(os.environ, LC_ALL="C"))
            dec.stdout.close()
            procs = [dec, awk]
        broken = False
        with open(path, "rb") as f:
            while True:
                if STOP.is_set():
                    raise Stopped()
                buf = f.read(CHUNK)
                if not buf:
                    break
                md5.update(buf)
                size += len(buf)
                if validate and not broken:
                    try:
                        dec.stdin.write(buf)
                    except BrokenPipeError:
                        broken = True
        if validate:
            try:
                dec.stdin.close()
            except BrokenPipeError:
                broken = True
            out = awk.stdout.read().decode()
            awk.wait()
            dec.wait()
            if STOP.is_set():
                raise Stopped()
            errf.seek(0)
            errtxt = errf.read().strip()
            if dec.returncode != 0 or broken:
                raise FileError(f"gzip decompression failed (corrupt or truncated file?): {errtxt}")
            if awk.returncode != 0:
                raise FileError(f"awk failed: {errtxt}")
            n, bad, fmt, rem = (int(x) for x in out.split())
            if n == 0:
                raise FileError("FASTQ contains no reads")
            if fmt or rem:
                raise FileError(f"malformed FASTQ: {fmt} bad records, {rem} trailing lines "
                                "(not 4-line records / seq and qual lengths differ)")
            return {"md5": md5.hexdigest(), "size": size, "reads": n, "bad_headers": bad}
        return {"md5": md5.hexdigest(), "size": size, "reads": None, "bad_headers": 0}
    finally:
        for p in procs:
            if p.poll() is None:
                killpg(p)
            reap(p)
        errf.close()


def shorten(path, tmp, cfg):
    if cfg.shorten_bin:
        cmd = [cfg.shorten_bin, path, "-o", tmp, "-f", str(cfg.keep_fields), "-t", str(cfg.threads)]
    else:
        log.warning("fastq_shorten_headers not found; using slower pigz|awk fallback")
        k = cfg.keep_fields
        awk = ("NR%4==1{s=$1; for(i=2;i<=" + str(k) + "&&i<=NF;i++) s=s\" \"$i; print s; next} {print}")
        gz = " ".join(cfg.gunzip)
        sh = (f"set -o pipefail; {gz} -dc \"$1\" | LC_ALL=C awk '{awk}' | "
              f"{cfg.gzip_cmd} > \"$2\"")
        cmd = ["bash", "-c", sh, "shorten", path, tmp]
    rc, out, err = run(cmd)
    if rc != 0:
        raise FileError(f"header shortening failed (rc={rc}): {err.strip()[-500:]}")


def recover_swaps(cfg):
    """Finish a header-fix swap that was interrupted between its two renames."""
    odir = os.path.join(cfg.dir, ORIG_DIR)
    if not os.path.isdir(odir):
        return
    for name in os.listdir(odir):
        target = os.path.join(cfg.dir, name)
        tmp = os.path.join(cfg.dir, f".{name}.shortening.tmp")
        if not os.path.lexists(target) and os.path.exists(tmp):
            st = State(cfg.sdir, name)
            if st.get("shortened_tmp_md5"):
                log.info("%s: completing interrupted header-fix swap", name)
                os.replace(tmp, target)


def swap_in(path, tmp, cfg, state, tmp_md5):
    name = os.path.basename(path)
    state.update(shortened_tmp_md5=tmp_md5)
    if os.path.islink(path):
        # the symlink target (raw data) is untouched; record where it pointed
        odir = os.path.join(cfg.dir, ORIG_DIR)
        os.makedirs(odir, exist_ok=True)
        keep = os.path.join(odir, name)
        if not os.path.lexists(keep):
            os.symlink(os.path.realpath(path), keep)
        os.replace(tmp, path)
        log.info("%s: replaced symlink with header-fixed file (original: %s)", name, keep)
    elif cfg.discard_original:
        os.replace(tmp, path)
        log.info("%s: replaced with header-fixed file (original discarded)", name)
    else:
        odir = os.path.join(cfg.dir, ORIG_DIR)
        os.makedirs(odir, exist_ok=True)
        keep = os.path.join(odir, name)
        if os.path.lexists(keep):
            if not os.path.samefile(keep, path):
                raise FileError(f"{keep} already exists and is a different file; not overwriting")
            os.replace(tmp, path)
        else:
            try:
                os.link(path, keep)          # atomic: original never disappears
                os.replace(tmp, path)
            except OSError:
                os.rename(path, keep)        # no hard links here: recover_swaps() covers the gap
                os.replace(tmp, path)
        log.info("%s: replaced with header-fixed file (original kept as %s)", name, keep)


def read_md5(path):
    """md5 from an existing <path>.md5 if it is well-formed and not older than
    the data file; else None."""
    mf = path + ".md5"
    try:
        if os.stat(mf).st_mtime < os.stat(path).st_mtime:
            log.warning("%s: %s is older than the file; recomputing", os.path.basename(path),
                        os.path.basename(mf))
            return None
        tok = open(mf).read().split()
    except OSError:
        return None
    if tok and re.fullmatch(r"[0-9a-fA-F]{32}", tok[0]):
        return tok[0].lower()
    log.warning("%s: cannot parse %s; recomputing", os.path.basename(path), os.path.basename(mf))
    return None


def write_md5(path, md5):
    name = os.path.basename(path)
    mf = path + ".md5"
    if os.path.exists(mf):
        try:
            old = open(mf).read().split()[0].lower()
        except (OSError, IndexError):
            old = ""
        if old == md5:
            return
        if old:
            log.warning("%s: existing %s had md5 %s, now %s; overwriting", name, os.path.basename(mf), old, md5)
    atomic_write(mf, f"{md5}  {name}\n")


def prepare(path, cfg, state):
    name = os.path.basename(path)
    st = os.stat(path)
    mf = path + ".md5"
    if (state.get("prepared") and state.get("size") == st.st_size
            and state.get("mtime_ns") == st.st_mtime_ns and os.path.exists(mf)):
        md5 = state.get("md5")
        write_md5(path, md5)
        log.info("%s: already prepared (md5 %s)", name, md5)
        return md5

    fastq = name.endswith(FASTQ_SUFFIXES)
    ont = False
    if fastq:
        ont = {"yes": True, "no": False}.get(cfg.ont) if cfg.ont != "auto" else detect_ont(path)
    kind = "ONT fastq" if ont else ("fastq" if fastq else name.rsplit(".", 1)[-1].upper())
    log.info("%s: computing md5%s (%s, %.2f GB)", name,
             " + checking headers" if ont else (" + validating" if fastq and cfg.validate else ""),
             kind, st.st_size / 1e9)

    if not fastq and cfg.validate and cfg.samtools:
        rc, out, err = run([cfg.samtools, "quickcheck", "-u", "-v", path])
        if rc != 0:
            raise FileError(f"samtools quickcheck failed: {(out + err).strip()}")

    # an existing <file>.md5 is reused (unless it predates the file, or
    # --verify-md5). ONT FASTQ is always read in full for the header check,
    # which recomputes the md5 anyway.
    existing = read_md5(path)
    if existing and not ont and not cfg.verify_md5:
        log.info("%s: using existing %s (md5 %s)", name, os.path.basename(mf), existing)
        state.update(prepared=True, size=st.st_size, mtime_ns=st.st_mtime_ns, md5=existing,
                     kind=kind, reads=None, shortened_tmp_md5=None, md5_source="existing")
        return existing

    t0 = time.time()
    res = scan(path, cfg, fastq, ont)
    log.info("%s: md5 %s%s (%.0f MB/s)", name, res["md5"],
             f", {res['reads']} reads" if res["reads"] else "",
             res["size"] / 1e6 / max(time.time() - t0, 1e-3))

    if ont and res["bad_headers"]:
        log.info("%s: %d/%d headers longer than %d characters; shortening to %d fields",
                 name, res["bad_headers"], res["reads"], cfg.max_header_len, cfg.keep_fields)
        if state.get("upload_md5"):
            state.update(upload_md5=None)  # any remote partial is of the old content
        tmp = os.path.join(cfg.dir, f".{name}.shortening.tmp")
        shorten(path, tmp, cfg)
        new = scan(tmp, cfg, True, True)
        if new["bad_headers"] or new["reads"] != res["reads"]:
            raise FileError(f"shortened file failed validation: {new['reads']} reads "
                            f"(expected {res['reads']}), {new['bad_headers']} headers still > {cfg.max_header_len} chars")
        swap_in(path, tmp, cfg, state, new["md5"])
        res = new
        st = os.stat(path)
        log.info("%s: headers fixed, new md5 %s", name, res["md5"])

    write_md5(path, res["md5"])
    state.update(prepared=True, size=st.st_size, mtime_ns=st.st_mtime_ns, md5=res["md5"],
                 kind=kind, reads=res["reads"], shortened_tmp_md5=None)
    return res["md5"]


# --------------------------------------------------------------------------
# remote side
# --------------------------------------------------------------------------

class Remote:
    def __init__(self, cfg):
        self.cfg = cfg

    def lftp(self, cmds, timeout=600):
        c = self.cfg
        script = [
            "set cmd:fail-exit yes",
            "set cmd:interactive no",
            f"set net:timeout {c.stall_timeout}",
            "set net:max-retries 4",
            "set net:reconnect-interval-base 10",
            "set net:reconnect-interval-multiplier 2",
            "set net:reconnect-interval-max 120",
            "set ftp:passive-mode yes",
            "set xfer:clobber yes",
        ] + [f"set {s}" for s in c.lftp_set] + [
            f"open {lftp_quote(c.host)}",
            f"user {lftp_quote(c.user)} {lftp_quote(c.password)}",
        ] + cmds
        return run([c.lftp, "-f", "/dev/stdin"], input="\n".join(script) + "\n", timeout=timeout)

    def rpath(self, name):
        rd = self.cfg.remote_dir
        return name if rd in ("", ".") else f"{rd.rstrip('/')}/{name}"

    def listing(self):
        """{name: size} for the remote dir; None if listing failed."""
        rd = self.cfg.remote_dir or "."
        cmds = []
        if rd not in ("", "."):
            cmds.append(f"mkdir -p -f {lftp_quote(rd)}")
        cmds.append(f"cls -1 -s --block-size=1 --filesize {lftp_quote(rd.rstrip('/') + '/')}")
        rc, out, err = self.lftp(cmds, timeout=300)
        if rc != 0:
            return None, err.strip()
        sizes = {}
        for line in out.splitlines():
            parts = line.strip().split(None, 1)
            if len(parts) == 2 and parts[0].isdigit():
                sizes[os.path.basename(parts[1].rstrip("/"))] = int(parts[0])
        return sizes, ""

    def size(self, name):
        """Remote size in bytes, None if absent; raises on connection failure."""
        rc, out, err = self.lftp([f"cls -1 -s --block-size=1 --filesize {lftp_quote(self.rpath(name))}"],
                                 timeout=300)
        if rc == 0:
            for line in out.splitlines():
                parts = line.strip().split(None, 1)
                if len(parts) == 2 and parts[0].isdigit():
                    return int(parts[0])
            return None
        if re.search(r"No such file|not found|550", err, re.I):
            return None
        raise IOError(err.strip() or f"lftp rc={rc}")

    def rm(self, name):
        rc, out, err = self.lftp([f"rm -f {lftp_quote(self.rpath(name))}"], timeout=300)
        if rc != 0:
            raise IOError(f"cannot delete remote {name}: {err.strip()}")

    def put(self, path, name, resume, size):
        c = self.cfg
        # generous per-attempt cap so a hung transfer is eventually killed;
        # stalls are normally caught much sooner by lftp's net:timeout
        timeout = 1800 + size / (c.min_rate * 1e6)
        if c.method == "ascp":
            env = dict(os.environ, ASPERA_SCP_PASS=c.password)
            dest = f"{c.user}@{c.aspera_host}:{c.remote_dir or '.'}"
            cmd = [c.ascp, "-QT", f"-l{c.ascp_rate}", "-k", "2", "-L-", path, dest]
            return run(cmd, timeout=timeout, env=env)
        flag = "-c " if resume else ""
        return self.lftp([f"put {flag}{lftp_quote(path)} -o {lftp_quote(self.rpath(name))}"],
                         timeout=timeout)

    def spot_check(self, path, name, size):
        """Compare first and last SPOT bytes of the remote file with local.
        Returns True (match), False (mismatch), None (could not download)."""
        c = self.cfg
        with open(path, "rb") as f:
            lhead = f.read(min(SPOT, size))
            f.seek(max(0, size - SPOT))
            ltail = f.read()
        fd, tmp = tempfile.mkstemp(dir=c.sdir, prefix=".spot.")
        os.close(fd)
        try:
            # head: download into an empty file and stop after SPOT bytes
            # tail: pre-size a sparse local file so `get -c` fetches only the end
            for which, offset, expect in (("head", 0, lhead), ("tail", max(0, size - SPOT), ltail)):
                with open(tmp, "wb") as f:
                    f.truncate(offset)
                if which == "head" and size > SPOT:
                    p = popen([c.lftp, "-f", "/dev/stdin"], stdin=subprocess.PIPE,
                              stdout=subprocess.PIPE, stderr=subprocess.DEVNULL)
                    try:
                        script = self._script_prefix() + [f"cat {lftp_quote(self.rpath(name))}"]
                        p.stdin.write(("\n".join(script) + "\n").encode())
                        p.stdin.close()
                        got = b""
                        deadline = time.time() + 600
                        while len(got) < SPOT and time.time() < deadline:
                            b = p.stdout.read(SPOT - len(got))
                            if not b:
                                break
                            got += b
                    finally:
                        killpg(p)
                        reap(p)
                else:
                    rc, out, err = self.lftp(
                        [f"get -c {lftp_quote(self.rpath(name))} -o {lftp_quote(tmp)}"], timeout=900)
                    if rc != 0:
                        log.debug("spot-check %s download failed: %s", which, err.strip())
                        return None
                    with open(tmp, "rb") as f:
                        f.seek(offset)
                        got = f.read()
                if len(got) < len(expect):
                    return None
                if got[:len(expect)] != expect:
                    log.warning("%s: remote %s bytes differ from local", name, which)
                    return False
            return True
        finally:
            os.unlink(tmp)

    def _script_prefix(self):
        c = self.cfg
        return ["set cmd:fail-exit yes", "set cmd:interactive no", f"set net:timeout {c.stall_timeout}",
                "set ftp:passive-mode yes"] + [f"set {s}" for s in c.lftp_set] + [
            f"open {lftp_quote(c.host)}", f"user {lftp_quote(c.user)} {lftp_quote(c.password)}"]


def upload(path, md5, cfg, remote, remote_sizes, state):
    name = os.path.basename(path)
    size = os.path.getsize(path)

    if state.get("uploaded_md5") == md5 and not cfg.force_reupload:
        rs = remote_sizes.get(name) if remote_sizes is not None else None
        if rs == size:
            log.info("%s: already uploaded and verified", name)
        else:
            log.info("%s: uploaded and verified in an earlier run (not in upload area now: "
                     "already submitted/moved by ENA?); use --force-reupload to send again", name)
        return "skipped"

    rsize = remote_sizes.get(name) if remote_sizes is not None else remote.size(name)
    resume = False
    if rsize is not None:
        ours = state.get("upload_md5") == md5
        if rsize == size and cfg.spot_check:
            ok = remote.spot_check(path, name, size)
            if ok:
                log.info("%s: complete copy already in upload area (size + head/tail match)", name)
                return finish_upload(path, name, md5, cfg, remote, state)
            if ok is None and ours:
                log.warning("%s: size matches but spot check unavailable; accepting on size", name)
                return finish_upload(path, name, md5, cfg, remote, state)
            log.info("%s: remote file has same size but %s; re-uploading", name,
                     "different content" if ok is False else "unknown origin")
            remote.rm(name)
        elif rsize == size and ours:
            return finish_upload(path, name, md5, cfg, remote, state)
        elif rsize < size and ours:
            resume = True
            log.info("%s: resuming partial upload at %.2f/%.2f GB", name, rsize / 1e9, size / 1e9)
        else:
            log.info("%s: remote copy (%d bytes) is not a partial of this file; deleting it", name, rsize)
            remote.rm(name)

    state.update(upload_md5=md5, uploaded_md5=None)
    for attempt in range(1, cfg.retries + 1):
        log.info("%s: upload attempt %d/%d%s (%.2f GB, %s)", name, attempt, cfg.retries,
                 " [resume]" if resume else "", size / 1e9, cfg.method)
        t0 = time.time()
        rc, out, err = remote.put(path, name, resume, size)
        dt = time.time() - t0
        try:
            rsize = remote.size(name)
        except IOError as e:
            rsize = None
            log.warning("%s: cannot check remote size: %s", name, e)
        if rc == 0 and rsize == size:
            log.info("%s: transferred in %.0f s; remote size matches", name, dt)
            if cfg.spot_check:
                ok = remote.spot_check(path, name, size)
                if ok is False:
                    log.warning("%s: content mismatch after upload; deleting and retrying", name)
                    remote.rm(name)
                    resume = False
                    continue
                if ok is None:
                    log.warning("%s: could not download head/tail for spot check; verified on size only", name)
            return finish_upload(path, name, md5, cfg, remote, state)
        why = "timed out" if rc is None else (f"rc={rc}" if rc else "")
        if rsize is not None and rsize > size:
            log.warning("%s: remote larger than local (%d > %d); deleting", name, rsize, size)
            remote.rm(name)
            resume = False
        else:
            resume = rsize is not None and rsize > 0
            log.warning("%s: attempt %d incomplete (%s; remote %s of %d bytes): %s", name, attempt, why,
                        rsize, size, (err or "").strip().splitlines()[-1:] or "")
        if attempt < cfg.retries:
            wait = min(600, 30 * 2 ** (attempt - 1))
            log.info("%s: retrying in %d s", name, wait)
            sleep(wait)
    raise FileError(f"upload failed after {cfg.retries} attempts (rerun to resume)")


def finish_upload(path, name, md5, cfg, remote, state):
    if cfg.upload_md5:
        rc, out, err = remote.lftp([f"put {lftp_quote(path + '.md5')} -o {lftp_quote(remote.rpath(name + '.md5'))}"])
        if rc != 0:
            raise IOError(f"md5 file upload failed: {err.strip()}")
    state.update(uploaded_md5=md5, uploaded_at=time.strftime("%Y-%m-%d %H:%M:%S"))
    log.info("%s: DONE (uploaded and verified)", name)
    return "uploaded"


# --------------------------------------------------------------------------
# driver
# --------------------------------------------------------------------------

def process(path, cfg, remote, remote_sizes):
    name = os.path.basename(path)
    state = State(cfg.sdir, name)
    try:
        md5 = prepare(path, cfg, state)
        if cfg.prepare_only:
            return name, "prepared", md5
        for i in range(3):  # connection-level errors outside the transfer loop
            try:
                return name, upload(path, md5, cfg, remote, remote_sizes, state), md5
            except IOError as e:
                log.warning("%s: %s", name, e)
                remote_sizes = None
                sleep(60 * (i + 1))
        raise FileError("repeated connection errors (rerun to resume)")
    except Stopped:
        return name, "interrupted", state.get("md5")
    except FileError as e:
        log.error("%s: %s", name, e)
        return name, f"FAILED: {e}", state.get("md5")
    except Exception as e:  # keep the other files going
        log.exception("%s: unexpected error", name)
        return name, f"FAILED: {e}", state.get("md5")


def find_files(d):
    files, skipped = [], []
    for name in sorted(os.listdir(d)):
        p = os.path.join(d, name)
        if name.startswith(".") or not os.path.isfile(p):
            continue
        if name.endswith(FASTQ_SUFFIXES + OTHER_SUFFIXES):
            files.append(p)
        elif name.endswith((".fastq", ".fq")):
            skipped.append(name)
    return files, skipped


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("dir", help="directory of *.fastq.gz / *.fq.gz / *.bam / *.cram")
    g = ap.add_argument_group("credentials / server")
    g.add_argument("--config", help="config file (default: ~/.ena_webin.conf if present)")
    g.add_argument("-u", "--user", help="Webin account, e.g. Webin-12345")
    g.add_argument("--password", help="Webin password (visible in `ps`/history; prefer config file)")
    g.add_argument("--password-file", help="file whose first line is the password")
    g.add_argument("--host", help="FTP host (default webin2.ebi.ac.uk)")
    g.add_argument("--remote-dir", help="directory in the upload area (default: top level)")
    g = ap.add_argument_group("transfer")
    g.add_argument("-j", "--jobs", type=int, default=4, help="files processed/uploaded in parallel (default 4)")
    g.add_argument("--method", choices=["lftp", "ascp"], help="transfer client (default lftp)")
    g.add_argument("--aspera-host", help="Aspera host (default webin.ebi.ac.uk)")
    g.add_argument("--ascp-rate", default="300M", help="ascp -l rate limit (default 300M)")
    g.add_argument("--retries", type=int, default=10, help="upload attempts per file per run (default 10)")
    g.add_argument("--stall-timeout", type=int, default=120,
                   help="seconds without progress before lftp reconnects and resumes (default 120)")
    g.add_argument("--min-rate", type=float, default=1.0,
                   help="MB/s floor used for the per-attempt time cap (default 1)")
    g.add_argument("--lftp-set", action="append", default=[], metavar="'VAR VALUE'",
                   help="extra lftp setting, repeatable (e.g. 'ssl:verify-certificate no')")
    g.add_argument("--upload-md5", action="store_true", help="also upload the <file>.md5 files")
    g.add_argument("--no-spot-check", dest="spot_check", action="store_false",
                   help="verify on remote size only (skip head/tail download)")
    g.add_argument("--force-reupload", action="store_true",
                   help="upload again even if an earlier run already verified the file")
    g = ap.add_argument_group("preparation")
    g.add_argument("--ont", choices=["auto", "yes", "no"], default="auto",
                   help="treat FASTQ as ONT (header check/fix): auto = read IDs are UUIDs (default)")
    g.add_argument("--max-header-len", type=int, default=256,
                   help="max ONT header line length incl. '@' (default 256, ENA limit)")
    g.add_argument("--keep-fields", type=int, default=2,
                   help="header fields kept when shortening ONT headers (default 2)")
    g.add_argument("--shorten-bin", help="path to fastq_shorten_headers")
    g.add_argument("--discard-original", action="store_true",
                   help="delete the original (long-header) file instead of keeping it in original_headers/")
    g.add_argument("-t", "--threads", type=int, default=4, help="pigz/shorten threads per file (default 4)")
    g.add_argument("--no-validate", dest="validate", action="store_false",
                   help="skip gzip/FASTQ/BAM integrity checks for non-ONT files")
    g.add_argument("--verify-md5", action="store_true",
                   help="recompute md5 (and validate gzip/FASTQ) even when <file>.md5 exists")
    g.add_argument("--prepare-only", action="store_true", help="md5 + header fix only, no upload")
    ap.add_argument("-v", "--verbose", action="store_true")
    ap.add_argument("--version", action="version", version=VERSION)
    cfg = ap.parse_args()

    cfg.dir = os.path.abspath(cfg.dir)
    if not os.path.isdir(cfg.dir):
        sys.exit(f"error: {cfg.dir} is not a directory")
    cfg.sdir = os.path.join(cfg.dir, STATE_DIR)
    os.makedirs(cfg.sdir, exist_ok=True)

    fmt = logging.Formatter("%(asctime)s %(levelname)-7s %(message)s", "%Y-%m-%d %H:%M:%S")
    for h in (logging.StreamHandler(sys.stderr), logging.FileHandler(os.path.join(cfg.sdir, "upload.log"))):
        h.setFormatter(fmt)
        log.addHandler(h)
    log.setLevel(logging.DEBUG if cfg.verbose else logging.INFO)

    # one instance per directory (e.g. a resubmitted job while the old one still runs)
    lockf = open(os.path.join(cfg.sdir, "lock"), "w")
    try:
        fcntl.flock(lockf, fcntl.LOCK_EX | fcntl.LOCK_NB)
    except BlockingIOError:
        sys.exit(f"error: another ena_upload.py is already running on {cfg.dir}")
    except OSError as e:  # e.g. Lustre/NFS mounted without flock support
        log.warning("cannot lock %s (%s); make sure only one instance runs on this directory", cfg.sdir, e)

    conf_path = cfg.config or "~/.ena_webin.conf"
    conf = read_config(conf_path, required=bool(cfg.config))
    cfg.user = cfg.user or os.environ.get("ENA_WEBIN_USER") or conf.get("user")
    if cfg.password_file:
        with open(os.path.expanduser(cfg.password_file)) as f:
            cfg.password = f.readline().rstrip("\n")
    cfg.password = cfg.password or os.environ.get("ENA_WEBIN_PASSWORD") or conf.get("password")
    cfg.host = cfg.host or conf.get("host") or "webin2.ebi.ac.uk"
    cfg.aspera_host = cfg.aspera_host or conf.get("aspera_host") or "webin.ebi.ac.uk"
    cfg.remote_dir = cfg.remote_dir or conf.get("remote_dir") or "."
    cfg.method = cfg.method or conf.get("method") or "lftp"

    # tools
    if shutil.which("pigz"):
        cfg.gunzip = ["pigz", "-p", str(max(2, cfg.threads // 2))]
        cfg.gzip_cmd = f"pigz -p {cfg.threads}"
    else:
        cfg.gunzip = ["gzip"]
        cfg.gzip_cmd = "gzip"
    cfg.samtools = shutil.which("samtools")
    here = os.path.dirname(os.path.realpath(__file__))
    cands = [cfg.shorten_bin, shutil.which("fastq_shorten_headers"),
             os.path.join(here, "fastq_shorten_headers", "target", "release", "fastq_shorten_headers")]
    cfg.shorten_bin = next((c for c in cands if c and os.path.isfile(c) and os.access(c, os.X_OK)), None)
    if cfg.shorten_bin is None and cfg.ont != "no":
        log.info("fastq_shorten_headers not found; ONT header fixes would use a slower awk fallback")

    if not cfg.prepare_only:
        if not cfg.user or not cfg.password:
            sys.exit("error: Webin user and password required (--user/--password[-file], "
                     "ENA_WEBIN_USER/ENA_WEBIN_PASSWORD, or config file); see --help")
        cfg.lftp = shutil.which("lftp")
        if not cfg.lftp:
            sys.exit("error: lftp not found on PATH (needed for upload and verification; "
                     "at CNAG: module load lftp)")
        if cfg.method == "ascp":
            cfg.ascp = shutil.which("ascp")
            if not cfg.ascp:
                sys.exit("error: --method ascp but ascp not found on PATH")

    signal.signal(signal.SIGTERM, on_signal)
    signal.signal(signal.SIGINT, on_signal)
    signal.signal(signal.SIGUSR1, on_signal)  # e.g. #SBATCH --signal=B:USR1@120

    recover_swaps(cfg)
    files, skipped = find_files(cfg.dir)
    for s in skipped:
        log.warning("%s: uncompressed FASTQ skipped (ENA requires gzip)", s)
    if not files:
        sys.exit(f"error: no *.fastq.gz / *.fq.gz / *.bam / *.cram files in {cfg.dir}")
    log.info("ena_upload.py %s: %d files in %s -> %s@%s:%s (%s, %d parallel)", VERSION, len(files), cfg.dir,
             cfg.user, cfg.aspera_host if cfg.method == "ascp" else cfg.host, cfg.remote_dir, cfg.method, cfg.jobs)

    remote = remote_sizes = None
    if not cfg.prepare_only:
        remote = Remote(cfg)
        remote_sizes, err = remote.listing()
        if remote_sizes is None:
            sys.exit(f"error: cannot connect/list upload area: {err}")
        log.info("connected; %d files currently in upload area %s", len(remote_sizes), cfg.remote_dir)

    results = []
    with ThreadPoolExecutor(max_workers=cfg.jobs) as ex:
        futs = [ex.submit(process, f, cfg, remote, remote_sizes) for f in files]
        try:
            for fut in as_completed(futs):
                results.append(fut.result())
        except KeyboardInterrupt:
            on_signal(signal.SIGINT, None)
            ex.shutdown(wait=True, cancel_futures=True)

    results.sort()
    good = {"uploaded", "skipped", "prepared"}
    tsv = os.path.join(cfg.dir, "ena_upload_md5.tsv")
    atomic_write(tsv, "".join(f"{n}\t{m}\n" for n, s, m in results if m))
    w = max(len(n) for n, _, _ in results)
    print(f"\n{'file':<{w}}  {'md5':<32}  status", file=sys.stderr)
    for n, s, m in results:
        print(f"{n:<{w}}  {m or '-':<32}  {s}", file=sys.stderr)
    nbad = sum(s not in good for _, s, _ in results) + (len(files) - len(results))
    if STOP.is_set():
        log.warning("stopped before finishing; rerun the same command to resume")
        sys.exit(143)
    if nbad:
        log.error("%d of %d files not completed; rerun the same command to resume", nbad, len(files))
        sys.exit(1)
    log.info("all %d files %s; md5 list in %s", len(files),
             "prepared" if cfg.prepare_only else "uploaded and verified", tsv)


if __name__ == "__main__":
    main()
