#!/usr/bin/env python3
"""Look for paths in a hifiasm unitig graph between the ends of two contigs.

hifiasm writes no contig-to-unitig map, but both its contig GFAs (*.p_ctg.gfa,
*.hap1.p_ctg.gfa, ...) and its unitig GFAs (*.p_utg.gfa, *.r_utg.gfa) list the reads
each segment is built from (`A` lines). A contig end is placed on the unitig graph
through its outermost reads; paths are then searched between the end unitigs of the
two contigs, for all four end pairings (a tail or head, to b head or tail).

Paths are listed shortest first. `gap` is the sequence between the two end unitigs
(the lengths of the unitigs between them, minus the overlaps of every link on the
path): negative when the end unitigs overlap directly. It counts from the ends of the
end unitigs, not the contig ends, so a contig that stops inside its end unitig makes
the real gap larger by the part of that unitig it leaves out (shown as `tail` / `head`
bp left in the end unitig, and added in `gap_from_contig_ends`).

Before the paths, every contig end is described: its end unitig, and whether the graph
goes on from there (links onward), stops (dead end), or the unitig has no links at all.
When there is no path, those lines say why.

Examples:
  graph_gap_check.py /path/to/hifiasm ptg000007l ptg000072l
  graph_gap_check.py /path/to/hifiasm -f checklist.tsv --graph r_utg
  graph_gap_check.py --ctg x.p_ctg.noseq.gfa --utg x.p_utg.noseq.gfa ptg000007l ptg000072l
"""

import argparse
import collections
import glob
import gzip
import heapq
import os
import re
import sys

FLIP = {"+": "-", "-": "+"}


def _open(path):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path)


def find_gfa(d, pattern):
    """The GFA in hifiasm directory `d` whose name ends in `pattern`(.noseq).gfa(.gz),
    preferring the .noseq one (faster to read)."""
    for suffix in (f".{pattern}.noseq.gfa", f".{pattern}.noseq.gfa.gz", f".{pattern}.gfa", f".{pattern}.gfa.gz"):
        hits = sorted(glob.glob(os.path.join(d, f"*{suffix}")))
        if len(hits) > 1:
            sys.exit(f"several files end in {suffix} in {d}: {', '.join(hits)}; use --ctg / --utg")
        if hits:
            return hits[0]
    return None


def contig_gfa_pattern(name):
    """Which contig GFA a hifiasm contig name comes from."""
    if name.startswith("h1tg"):
        return "hap1.p_ctg"
    if name.startswith("h2tg"):
        return "hap2.p_ctg"
    if name.startswith("atg"):
        return "a_ctg"
    return "p_ctg"


class Contigs:
    """Contig lengths and links, and every contig's reads ordered along it, from contig GFAs."""

    def __init__(self, paths):
        self.length, self.links = {}, collections.defaultdict(set)
        self.places = collections.defaultdict(list)   # contig -> [(start, end, strand, read)]
        self.read_ctg = {}
        for path in paths:
            with _open(path) as f:
                for line in f:
                    t = line[:2]
                    if t == "A\t":
                        c = line.split("\t", 7)
                        off = int(c[2])
                        self.places[c[1]].append((off, off + int(c[6]) - int(c[5]), c[3], c[4]))
                        self.read_ctg[c[4]] = c[1]
                    elif t == "S\t":
                        c = line.rstrip("\n").split("\t")
                        m = re.search(r"LN:i:(\d+)", line)
                        self.length[c[1]] = int(m.group(1)) if m else len(c[2])
                    elif t == "L\t":
                        c = line.split("\t")
                        self.links[(c[1], c[2])].add((c[3], c[4], c[5]))
                        self.links[(c[3], FLIP[c[4]])].add((c[1], FLIP[c[2]], c[5]))
        for v in self.places.values():
            v.sort()


class Unitigs:
    """hifiasm unitig graph: lengths, read depth (rd:i), oriented links with overlaps, and
    the unitig, offset and strand of every read."""

    def __init__(self, path):
        self.length, self.depth = {}, {}
        self.out = collections.defaultdict(list)    # (u, o) -> [(v, ov, overlap)]
        self.read = {}                              # read -> (unitig, offset, strand, read length)
        with _open(path) as f:
            for line in f:
                t = line[:2]
                if t == "A\t":
                    c = line.split("\t", 7)
                    self.read.setdefault(c[4], (c[1], int(c[2]), c[3], int(c[6]) - int(c[5])))
                elif t == "S\t":
                    c = line.rstrip("\n").split("\t")
                    m = re.search(r"LN:i:(\d+)", line)
                    self.length[c[1]] = int(m.group(1)) if m else len(c[2])
                    m = re.search(r"rd:i:(\d+)", line)
                    self.depth[c[1]] = int(m.group(1)) if m else None
                elif t == "L\t":
                    c = line.split("\t")
                    m = re.match(r"(\d+)M$", c[5])
                    ov = int(m.group(1)) if m else 0
                    self.out[(c[1], c[2])].append((c[3], c[4], ov))
                    self.out[(c[3], FLIP[c[4]])].append((c[1], FLIP[c[2]], ov))
        # duplicate links (both directions written) collapse
        for k, v in self.out.items():
            self.out[k] = sorted(set(v))

    def median_depth(self):
        """Length-weighted median read depth of the unitigs."""
        v = sorted((d, self.length[u]) for u, d in self.depth.items() if d is not None)
        half, s = sum(n for _, n in v) / 2, 0
        for d, n in v:
            s += n
            if s >= half:
                return d
        return None


def contig_end(ctgs, utg, ctg, side, max_reads=20):
    """Where contig `ctg` leaves the unitig graph at `side` ('head' or 'tail'), as
    (unitig, orientation along the contig, bp of that unitig beyond the contig end),
    from the outermost contig read that is in a unitig; None if none of the outermost
    `max_reads` is."""
    reads = ctgs.places.get(ctg)
    if not reads:
        return None
    order = reads if side == "head" else sorted(reads, key=lambda x: -x[1])
    for start, end, st, rd in order[:max_reads]:
        if rd not in utg.read:
            continue
        u, uoff, ust, rlen = utg.read[rd]
        o = "+" if st == ust else "-"
        # bp of the unitig beyond the contig end, in the contig's direction at this side
        L = utg.length[u]
        # read occupies [uoff, uoff+rlen) in the unitig; the contig occupies [start, end)
        if side == "tail":
            # contig sequence beyond this read's end
            past = ctgs.length[ctg] - end
            left = (L - (uoff + rlen) if o == "+" else uoff) - past
        else:
            past = start
            left = (uoff if o == "+" else L - (uoff + rlen)) - past
        return u, o, max(left, 0)
    return None


def dijkstra(utg, src, dst, banned_nodes, banned_edges, limit):
    """Shortest path src -> dst, by the bp added after src (unitig length minus overlap for
    every step), over oriented nodes; no unitig used twice. (cost, [nodes]) or None."""
    dist, prev = {src: 0}, {}
    heap = [(0, src)]
    while heap:
        d, n = heapq.heappop(heap)
        if n == dst:
            path = [n]
            while path[-1] in prev:
                path.append(prev[path[-1]])
            return d, path[::-1]
        if d > dist.get(n, float("inf")) or d > limit:
            continue
        for v, ov, overlap in utg.out.get(n, ()):
            m = (v, ov)
            if (n, m) in banned_edges or v in banned_nodes:
                continue
            nd = d + utg.length[v] - overlap
            if nd < dist.get(m, float("inf")):
                dist[m], prev[m] = nd, n
                heapq.heappush(heap, (nd, m))
    return None


def k_shortest(utg, src, dst, k, limit):
    """Yen's k shortest loopless paths src -> dst (no unitig twice): [(cost, [nodes])]."""
    first = dijkstra(utg, src, dst, set(), set(), limit)
    if first is None:
        return []
    found, cand, seen = [first], [], {tuple(first[1])}

    def cost(path):
        c = 0
        for a, b in zip(path, path[1:]):
            c += utg.length[b[0]] - max(ov for v, o, ov in utg.out[a] if (v, o) == b)
        return c

    while len(found) < k:
        last = found[-1][1]
        for i in range(len(last) - 1):
            root = last[: i + 1]
            banned_edges = {(p[i], p[i + 1]) for _, p in found if p[: i + 1] == root and len(p) > i + 1}
            banned_nodes = {n[0] for n in root[:-1]}
            spur = dijkstra(utg, root[-1], dst, banned_nodes, banned_edges, limit - cost(root))
            if spur is None:
                continue
            path = root[:-1] + spur[1]
            if len({n[0] for n in path}) < len(path) or tuple(path) in seen:
                continue
            seen.add(tuple(path))
            heapq.heappush(cand, (cost(path), path))
        if not cand:
            break
        c, p = heapq.heappop(cand)
        if c > limit:
            break
        found.append((c, p))
    return found


def gap_of(utg, path):
    """bp between the two end unitigs: interior unitig lengths minus every link's overlap."""
    if len(path) == 1:
        return None
    inner = sum(utg.length[u] for u, _ in path[1:-1])
    ovs = sum(max(ov for v, o, ov in utg.out[a] if (v, o) == b) for a, b in zip(path, path[1:]))
    return inner - ovs


def check_pair(ctgs, utg, a, b, k, limit):
    rows, notes = [], []
    for name in (a, b):
        if name not in ctgs.length:
            notes.append(f"{name}: not in the contig GFA")
    if notes:
        return rows, notes
    for sa, sb in (("tail", "head"), ("tail", "tail"), ("head", "head"), ("head", "tail")):
        ea, eb = contig_end(ctgs, utg, a, sa), contig_end(ctgs, utg, b, sb)
        oa = "+" if sa == "tail" else "-"      # a laid out so its `sa` end is the right end
        ob = "+" if sb == "head" else "-"      # b laid out so its `sb` end is the left end
        join = f"{a}{oa} {b}{ob}"
        if ea is None or eb is None:
            notes.append(f"{join}: {'a' if ea is None else 'b'} end not placed in the unitig graph")
            continue
        # exit node oriented along the join; entry node too
        ex = (ea[0], ea[1] if oa == "+" else FLIP[ea[1]])
        en = (eb[0], eb[1] if ob == "+" else FLIP[eb[1]])
        if ex[0] == en[0]:
            same = "same orientation" if ex == en else "opposite orientations"
            notes.append(f"{join}: both ends are in {ex[0]} ({same}): the contigs share that unitig")
            continue
        for c, path in k_shortest(utg, ex, en, k, limit):
            gap = gap_of(utg, path)
            rows.append((gap, join, sa, sb, ea[2], eb[2], path))
    rows.sort(key=lambda r: r[0])
    return rows, notes


def fmt_path(utg, path):
    return " ".join(f"{u}{o}({utg.length[u]:,}bp,{utg.depth.get(u)}x)" for u, o in path)


def describe_end(ctgs, utg, c, side):
    """One line on where contig end `c` `side` sits in the unitig graph."""
    e = contig_end(ctgs, utg, c, side)
    if e is None:
        return f"{c} {side}: none of its outermost reads is in a unitig"
    u, o, left = e
    onward = len(utg.out.get((u, o if side == "tail" else FLIP[o]), ()))
    if not utg.out.get((u, "+")) and not utg.out.get((u, "-")):
        links = "isolated unitig, no links at all"
    elif onward:
        links = f"{onward} link(s) onward"
    else:
        links = "dead end: no link onward"
    whole = "the whole contig is this one unitig; " if utg.length[u] == ctgs.length[c] else ""
    return (f"{c} {side}: {u}{o} ({utg.length[u]:,} bp, {utg.depth[u]}x), "
            f"{left:,} bp of it past the contig end; {whole}{links}")


def unitig_contigs(utg, ctgs):
    """Contigs carrying reads of each unitig: {unitig: Counter(contig -> reads)}."""
    where = collections.defaultdict(collections.Counter)
    for rd, (u, _, _, _) in utg.read.items():
        c = ctgs.read_ctg.get(rd)
        if c:
            where[u][c] += 1
    return where


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("hifiasm_dir", nargs="?", help="hifiasm output directory (finds the GFAs in it)")
    p.add_argument("contigs", nargs="*", help="two contig names (ptg..., h1tg..., h2tg...)")
    p.add_argument("-f", "--pairs", help="TSV of contig pairs, one pair per line (first two columns)")
    p.add_argument("--graph", default="p_utg", choices=["p_utg", "r_utg"],
                   help="unitig graph to search: p_utg (default; the graph the contigs were built "
                        "from, bubbles popped) or r_utg (raw, with every bubble)")
    p.add_argument("--ctg", action="append", help="contig GFA (instead of finding it in the directory; repeatable)")
    p.add_argument("--utg", help="unitig GFA (instead of finding it in the directory)")
    p.add_argument("-k", type=int, default=10, help="paths per end pairing (default 10)")
    p.add_argument("--max-bp", type=int, default=5_000_000,
                   help="longest path to search, bp added after the exit unitig (default 5,000,000)")
    a = p.parse_args()

    # a directory may be omitted when --ctg and --utg are given
    if a.hifiasm_dir and not os.path.isdir(a.hifiasm_dir):
        a.contigs.insert(0, a.hifiasm_dir)
        a.hifiasm_dir = None
    pairs = []
    if a.pairs:
        with open(a.pairs) as f:
            for line in f:
                c = line.split()
                if len(c) >= 2 and not line.startswith("#"):
                    pairs.append((c[0], c[1]))
    if a.contigs:
        if len(a.contigs) != 2:
            p.error("give two contig names")
        pairs.append(tuple(a.contigs))
    if not pairs:
        p.error("give two contig names or --pairs")

    ctg_paths = a.ctg or []
    if not ctg_paths:
        if not a.hifiasm_dir:
            p.error("give the hifiasm directory, or --ctg and --utg")
        for pat in sorted({contig_gfa_pattern(n) for pr in pairs for n in pr}):
            g = find_gfa(a.hifiasm_dir, pat)
            if g is None:
                sys.exit(f"no *.{pat}.gfa in {a.hifiasm_dir}")
            ctg_paths.append(g)
    utg_path = a.utg or (a.hifiasm_dir and find_gfa(a.hifiasm_dir, a.graph))
    if not utg_path:
        sys.exit(f"no *.{a.graph}.gfa in {a.hifiasm_dir}")

    print(f"# contigs: {', '.join(ctg_paths)}", file=sys.stderr)
    print(f"# unitigs: {utg_path}", file=sys.stderr)
    ctgs, utg = Contigs(ctg_paths), Unitigs(utg_path)
    where = unitig_contigs(utg, ctgs)
    med = utg.median_depth()
    print(f"# unitig graph: {len(utg.length):,} unitigs, length-weighted median depth {med}x")

    for x, y in pairs:
        print(f"\n## {x} ({ctgs.length.get(x, 0):,} bp) .. {y} ({ctgs.length.get(y, 0):,} bp)")
        for (c, o), links in ctgs.links.items():
            for d, od, cig in links:
                if {c, d} == {x, y}:
                    print(f"contig link in the contig GFA: {c}{o} -> {d}{od} ({cig})")
        for c in (x, y):
            if c in ctgs.length:
                for side in ("head", "tail"):
                    print(f"end: {describe_end(ctgs, utg, c, side)}")
        rows, notes = check_pair(ctgs, utg, x, y, a.k, a.max_bp)
        for n in notes:
            print(f"note: {n}")
        if not rows:
            print(f"no path within {a.max_bp:,} bp")
            continue
        print("rank\tjoin\tgap_bp\tgap_from_contig_ends\tunitigs\tmin_inner_depth\tleft_in_end_unitigs\tpath\t"
              "inner_unitigs_in_other_contigs")
        for i, (gap, join, sa, sb, la, lb, path) in enumerate(rows, 1):
            inner = path[1:-1]
            mind = min((utg.depth[u] for u, _ in inner if utg.depth[u] is not None), default="")
            others = []
            for u, _ in inner:
                cs = [f"{c}:{n}" for c, n in where.get(u, collections.Counter()).most_common(3)]
                if cs:
                    others.append(f"{u}[{','.join(cs)}]")
            print(f"{i}\t{join}\t{gap:,}\t{gap + la + lb:,}\t{len(path)}\t{mind}\t{sa} {la:,} / {sb} {lb:,}\t"
                  f"{fmt_path(utg, path)}\t{' '.join(others) or '-'}")


if __name__ == "__main__":
    main()
