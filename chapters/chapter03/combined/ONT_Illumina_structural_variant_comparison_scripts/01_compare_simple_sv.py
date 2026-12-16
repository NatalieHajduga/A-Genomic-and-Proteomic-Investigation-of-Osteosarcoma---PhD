#!/usr/bin/env python3
"""Compare PASS Sniffles2 and Manta DEL/DUP/INS records on primary chromosomes."""
import argparse
from bisect import bisect_left, bisect_right
from collections import Counter, defaultdict, deque
import csv
from dataclasses import dataclass
from fractions import Fraction
import gzip
from pathlib import Path

TYPES = ("DEL", "DUP", "INS")
PRIMARY = {str(i) for i in range(1, 23)} | {"X", "Y"}


@dataclass(frozen=True)
class Call:
    chrom: str
    pos: int
    end: int
    length: int
    identifier: str


def read_vcf(path, expected_sample, min_size):
    opener = gzip.open if path.suffix == ".gz" else open
    calls = {svtype: [] for svtype in TYPES}
    counters = Counter()
    header_seen = False
    with opener(path, "rt") as handle:
        for line in handle:
            if line.startswith("#CHROM\t"):
                observed = line.rstrip("\r\n").split("\t")[9:]
                if observed != [expected_sample]:
                    raise ValueError(f"{path}: expected {expected_sample}, found {observed}")
                header_seen = True
            if line.startswith("#"):
                continue

            chrom, pos, identifier, _, alt, _, status, info = line.rstrip("\r\n").split("\t", 8)[:8]
            info = info.split("\t", 1)[0]
            if status != "PASS":
                counters[("ALL", "not_PASS")] += 1
                continue
            chrom = chrom.removeprefix("chr")
            tags = dict(item.split("=", 1) for item in info.split(";") if "=" in item)
            svtype = tags.get("SVTYPE", "UNKNOWN")
            if chrom not in PRIMARY:
                counters[(svtype, "non_primary_contig")] += 1
                continue
            if svtype not in calls:
                counters[(svtype, "outside_this_comparison")] += 1
                continue

            if "," in alt:
                counters[(svtype, "multiallelic_record")] += 1
                continue
            try:
                size = abs(int(tags["SVLEN"]))
            except (KeyError, ValueError):
                counters[(svtype, "missing_or_invalid_SVLEN")] += 1
                continue
            if size == 0:
                counters[(svtype, "missing_or_invalid_SVLEN")] += 1
                continue
            if size < min_size:
                counters[(svtype, "below_minimum_length")] += 1
                continue

            start = int(pos)
            try:
                end = start if svtype == "INS" else int(tags["END"])
            except (KeyError, ValueError):
                counters[(svtype, "missing_or_invalid_END")] += 1
                continue
            if start < 1 or start > end or (svtype != "INS" and start == end):
                counters[(svtype, "missing_or_invalid_END")] += 1
                continue
            calls[svtype].append(Call(chrom, start, end, size, identifier))

    if not header_seen:
        raise ValueError(f"{path}: no #CHROM header")
    for values in calls.values():
        values.sort(key=lambda c: (c.chrom, c.pos, c.end, c.length, c.identifier))
    return calls, counters


def candidate_edges(left, right, svtype, max_distance, min_ratio, min_overlap):
    by_chrom = defaultdict(list)
    for j, call in enumerate(right):
        by_chrom[call.chrom].append(j)
    positions = {chrom: [right[j].pos for j in indices]
                 for chrom, indices in by_chrom.items()}
    graph = {}
    for i, a in enumerate(left):
        keys = positions.get(a.chrom, [])
        start = bisect_left(keys, a.pos - max_distance)
        stop = bisect_right(keys, a.pos + max_distance)
        matches = []
        for j in by_chrom[a.chrom][start:stop]:
            b = right[j]
            pos_delta = abs(a.pos - b.pos)
            end_delta = 0 if svtype == "INS" else abs(a.end - b.end)
            if end_delta > max_distance:
                continue
            ratio = Fraction(min(a.length, b.length), max(a.length, b.length))
            if ratio < min_ratio:
                continue
            if svtype != "INS":
                overlap = min(a.end, b.end) - max(a.pos, b.pos)
                if overlap <= 0 or Fraction(overlap, max(a.end-a.pos, b.end-b.pos)) < min_overlap:
                    continue
            matches.append((pos_delta + end_delta, -ratio, j))
        graph[i] = [j for _, _, j in sorted(matches)]
    return graph


def one_to_one(graph):
    """Deterministic maximum-cardinality matching on the candidate graph."""
    left_match, right_match = {}, {}
    # Process calls with fewer candidates first; search in ranked edge order.
    for root in sorted(graph, key=lambda i: (len(graph[i]), i)):
        queue, visited, parent = deque([root]), {root}, {}
        free_right = None
        while queue and free_right is None:
            i = queue.popleft()
            for j in graph[i]:
                if j in parent:
                    continue
                parent[j] = i
                if j not in right_match:
                    free_right = j
                    break
                other = right_match[j]
                if other not in visited:
                    visited.add(other)
                    queue.append(other)
        j = free_right
        while j is not None:
            i = parent[j]
            previous = left_match.get(i)
            left_match[i], right_match[j] = j, i
            j = previous
    return left_match


def write_table(path, columns, rows):
    with path.open("x", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(columns)
        writer.writerows(rows)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--ont", type=Path, required=True)
    p.add_argument("--ont-sample", required=True)
    p.add_argument("--illumina", type=Path, required=True)
    p.add_argument("--illumina-sample", required=True)
    p.add_argument("--output-dir", type=Path, required=True)
    p.add_argument("--distance", type=int, nargs="+", default=[500, 100])
    p.add_argument("--min-size", type=int, default=50)
    p.add_argument("--size-ratio", type=Fraction, default=Fraction("0.70"))
    p.add_argument("--reciprocal-overlap", type=Fraction, default=Fraction("0.50"))
    a = p.parse_args()
    if (a.output_dir.exists() or a.min_size < 1 or any(d < 0 for d in a.distance)
            or len(a.distance) != len(set(a.distance)) or not 0 < a.size_ratio <= 1
            or not 0 < a.reciprocal_overlap <= 1):
        p.error("Output directory must be new; use unique non-negative distances, "
                "minimum size ≥1 and similarity fractions in (0, 1].")
    try:
        ont, ont_ex = read_vcf(a.ont, a.ont_sample, a.min_size)
        illumina, illumina_ex = read_vcf(a.illumina, a.illumina_sample, a.min_size)
    except (OSError, ValueError) as exc:
        p.exit(1, f"ERROR: {exc}\n")

    summary_cols = ("Distance_bp", "SVTYPE", "ONT_eligible", "Illumina_eligible",
                    "Matched_pairs", "ONT_unmatched_eligible", "Illumina_unmatched_eligible",
                    "ONT_multiple_candidates", "Illumina_multiple_candidates")
    summary, pairs = [], []
    for distance in a.distance:
        for svtype in TYPES:
            left, right = ont[svtype], illumina[svtype]
            graph = candidate_edges(left, right, svtype, distance, a.size_ratio, a.reciprocal_overlap)
            assigned = one_to_one(graph)
            right_degree = Counter(j for indices in graph.values() for j in indices)
            n = len(assigned)
            summary.append((distance, svtype, len(left), len(right), n, len(left)-n, len(right)-n,
                            sum(len(indices) > 1 for indices in graph.values()),
                            sum(degree > 1 for degree in right_degree.values())))
            for i, j in sorted(assigned.items()):
                c, d = left[i], right[j]
                pairs.append((distance, svtype, "chr"+c.chrom, c.identifier, c.pos, c.end, c.length,
                              d.identifier, d.pos, d.end, d.length,
                              abs(c.pos-d.pos), abs(c.end-d.end), len(graph[i]), right_degree[j]))

    a.output_dir.mkdir(parents=True, exist_ok=False)
    write_table(a.output_dir / "summary.tsv", summary_cols, summary)
    write_table(a.output_dir / "matches.tsv",
                ("Distance_bp", "SVTYPE", "Chrom", "ONT_ID", "ONT_POS", "ONT_END", "ONT_SVLEN_abs",
                 "Illumina_ID", "Illumina_POS", "Illumina_END", "Illumina_SVLEN_abs",
                 "POS_delta_bp", "END_delta_bp", "ONT_candidates", "Illumina_candidates"), pairs)
    write_table(a.output_dir / "excluded.tsv", ("Platform", "SVTYPE", "Reason", "Records"),
                ((platform, svtype, reason, n)
                 for platform, counts in (("ONT", ont_ex), ("Illumina", illumina_ex))
                 for (svtype, reason), n in sorted(counts.items())))
    write_table(a.output_dir / "settings.tsv", ("Parameter", "Value"),
                (("ONT_VCF", a.ont.resolve()), ("ONT_sample", a.ont_sample),
                 ("Illumina_VCF", a.illumina.resolve()), ("Illumina_sample", a.illumina_sample),
                 ("Chromosomes", "1-22,X,Y"), ("Filter", "PASS"),
                 ("Distance_bp", ",".join(map(str, a.distance))), ("Minimum_SVLEN_bp", a.min_size),
                 ("Minimum_size_ratio", str(a.size_ratio)),
                 ("Minimum_reciprocal_overlap_DEL_DUP", str(a.reciprocal_overlap)),
                 ("Assignment", "deterministic maximum-cardinality candidate matching"),
                 ("INS_sequence_comparison", "not performed")))
    print("Output:", a.output_dir)
    print("\t".join(summary_cols))
    for row in summary:
        print("\t".join(map(str, row)))


if __name__ == "__main__":
    main()
