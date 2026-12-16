#!/usr/bin/env python3
"""Compare PASS BND junctions; run alongside 01_compare_simple_sv.py."""
import argparse
from bisect import bisect_left, bisect_right
from collections import Counter, defaultdict
from dataclasses import dataclass
import gzip
from pathlib import Path
import re
import runpy
from typing import Optional

VERSION = "2.0"
PRIMARY = {str(i): i for i in range(1, 23)} | {"X": 23, "Y": 24}
BND = re.compile(r'([^\[\],]*)([\[\]])([^:\[\],]+):([0-9]+)\2([^\[\],]*)')


@dataclass(frozen=True)
class Record:
    identifier: str
    mate: str
    local: tuple
    remote: tuple
    cipos: Optional[tuple]

    @property
    def key(self):
        return tuple(sorted((self.local, self.remote)))


def parse_alt(chrom, pos, alt):
    m = BND.fullmatch(alt)
    if not m:
        return None
    prefix, bracket, partner, partner_pos, suffix = m.groups()
    if bool(prefix) == bool(suffix):
        return None
    # Sides denote the reference flank retained at each endpoint.
    return (chrom.removeprefix("chr"), pos, "L" if prefix else "R"), (
        partner.removeprefix("chr"), int(partner_pos), "R" if bracket == "[" else "L")


def parse_cipos(value):
    try:
        lo, hi = map(int, value.split(","))
    except ValueError:
        return None
    return (lo, hi) if lo <= hi else None


def within_cipos(referenced_pos, record):
    delta = referenced_pos - record.local[1]
    return delta == 0 or (
        record.cipos is not None and record.cipos[0] <= delta <= record.cipos[1]
    )


def read_calls(path, expected, use_mates):
    opener = gzip.open if path.suffix == ".gz" else open
    audit = Counter()
    records = []
    with opener(path, "rt") as handle:
        observed = None
        for line in handle:
            if line.startswith("#CHROM\t"):
                observed = line.rstrip().split("\t")[9:]
                if observed != [expected]:
                    raise ValueError(f"{path}: expected sample {expected}, found {observed}")
            if line.startswith("#"):
                continue
            chrom, pos, ident, _, alt, _, status, info = line.rstrip().split("\t", 8)[:8]
            tags = dict(item.split("=", 1) for item in info.split(";") if "=" in item)
            if status != "PASS":
                continue
            if tags.get("SVTYPE") == "INV":
                audit["PASS_INV_records_outside_scope"] += 1
            if tags.get("SVTYPE") != "BND":
                continue
            audit["PASS_BND_records"] += 1
            ends = parse_alt(chrom, int(pos), alt)
            if ends is None:
                audit["unsupported_ALT"] += 1
                continue
            local, remote = ends
            if any(end[0] not in PRIMARY or end[1] < 1 for end in ends):
                audit["endpoint_outside_primary_or_invalid"] += 1
                continue
            if local[:2] == remote[:2]:
                audit["same_coordinate_endpoints_not_assessed"] += 1
                continue
            records.append(Record(ident, tags.get("MATEID", "."), local, remote,
                                  parse_cipos(tags.get("CIPOS", "."))))
    if observed is None:
        raise ValueError(f"{path}: no #CHROM header")

    conflicts = set()
    reconciled = {}
    exact = set()
    mates = {}
    if use_mates:
        by_id = {}
        for r in records:
            if r.identifier in ("", "."):
                continue
            if r.identifier in by_id:
                raise ValueError(f"{path}: duplicate eligible Manta ID {r.identifier}")
            by_id[r.identifier] = r
        for r in records:
            if r.mate in ("", "."):
                audit["eligible_records_without_MATEID"] += 1
            elif r.mate not in by_id:
                audit["eligible_records_with_mate_not_eligible"] += 1
            else:
                m = by_id[r.mate]
                mates[r] = m
                if m.mate != r.identifier or m.identifier == r.identifier:
                    audit["mate_ID_conflict_records"] += 1
                    conflicts.update((r, m))
                elif ((r.local[0], r.local[2], r.remote[0], r.remote[2]) !=
                      (m.remote[0], m.remote[2], m.local[0], m.local[2])):
                    audit["mate_chromosome_or_orientation_conflict_records"] += 1
                    conflicts.update((r, m))
                elif (r.local, r.remote) == (m.remote, m.local):
                    exact.add(r)
                elif r.local[:2] == m.local[:2]:
                    audit["mate_same_coordinate_records_not_assessed"] += 1
                    conflicts.update((r, m))
                elif within_cipos(r.remote[1], m) and within_cipos(m.remote[1], r):
                    reconciled[r] = tuple(sorted((r.local, m.local)))
                else:
                    audit["mate_offset_not_supported_by_CIPOS_records"] += 1
                    conflicts.update((r, m))
        audit["mate_conflict_records_not_assessed"] = len(conflicts)
        audit["eligible_records_with_exact_reciprocal_mate"] = len(exact - conflicts)
        audit["eligible_records_reconciled_using_CIPOS"] = len(reconciled.keys() - conflicts)

    groups = defaultdict(list)
    for r in records:
        if r not in conflicts:
            groups[reconciled.get(r, r.key)].append(r.identifier)
    audit["eligible_BND_records_after_mate_checks"] = sum(map(len, groups.values()))
    audit["eligible_unique_junction_keys"] = len(groups)
    audit["duplicate_records_collapsed"] = audit["eligible_BND_records_after_mate_checks"] - len(groups)
    audit["keys_with_multiple_records"] = sum(len(ids) > 1 for ids in groups.values())
    audit["keys_intrachromosomal"] = sum(a[0] == b[0] for a, b in groups)
    audit["keys_interchromosomal"] = len(groups) - audit["keys_intrachromosomal"]
    reconciled_pairs = [(r, mates[r]) for r in reconciled if r not in conflicts
                        and r.identifier < mates[r].identifier]
    return groups, audit, sorted(reconciled_pairs, key=lambda pair: pair[0].identifier)


def rank_group(key):
    a, b = key
    return a[0], b[0], a[2], b[2]


def graph_for(left, right, distance):
    right_groups = defaultdict(list)
    for j, key in enumerate(right):
        right_groups[rank_group(key)].append(j)
    for indices in right_groups.values():
        indices.sort(key=lambda j: right[j][0][1])
    positions = {k: [right[j][0][1] for j in ids] for k, ids in right_groups.items()}
    graph = {}
    for i, key in enumerate(left):
        group = rank_group(key)
        p1, p2 = (end[1] for end in key)
        keys = positions.get(group, [])
        lo, hi = bisect_left(keys, p1-distance), bisect_right(keys, p1+distance)
        candidates = []
        for j in right_groups[group][lo:hi]:
            q1, q2 = (end[1] for end in right[j])
            if abs(p2-q2) <= distance:
                candidates.append((abs(p1-q1)+abs(p2-q2), j))
        graph[i] = [j for _, j in sorted(candidates)]
    return graph


def endpoint_text(key):
    return tuple(f"chr{chrom}:{pos}:{side}" for chrom, pos, side in key)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--version", action="version", version=VERSION)
    p.add_argument("--ont", type=Path, required=True)
    p.add_argument("--ont-sample", required=True)
    p.add_argument("--illumina", type=Path, required=True)
    p.add_argument("--illumina-sample", required=True)
    p.add_argument("--output-dir", type=Path, required=True)
    p.add_argument("--distance", type=int, nargs="+", default=[500, 100])
    a = p.parse_args()
    if (a.output_dir.exists() or min(a.distance) < 0
            or len(a.distance) != len(set(a.distance))):
        p.error("Use a new output directory and unique, non-negative distances.")
    try:
        tools = runpy.run_path(str(Path(__file__).with_name("01_compare_simple_sv.py")))
        match, write = tools["one_to_one"], tools["write_table"]
        ont, ont_audit, _ = read_calls(a.ont, a.ont_sample, False)
        illumina, ill_audit, reconciled = read_calls(a.illumina, a.illumina_sample, True)
    except (OSError, ValueError) as exc:
        p.exit(1, f"ERROR: {exc}\n")

    left, right = sorted(ont), sorted(illumina)
    counts, pairs = [], []
    for d in a.distance:
        graph = graph_for(left, right, d)
        assigned = match(graph)
        ambiguity = Counter(j for options in graph.values() for j in options)
        bins = ("intra", "inter")
        left_group = Counter(bins[k[0][0] != k[1][0]] for k in left)
        right_group = Counter(bins[k[0][0] != k[1][0]] for k in right)
        shared_group = Counter(bins[left[i][0][0] != left[i][1][0]] for i in assigned)
        for group in bins + ("all",):
            n_left, n_right, n_shared = ((len(left), len(right), len(assigned)) if group == "all"
                                         else (left_group[group], right_group[group], shared_group[group]))
            counts.append((d, group, n_left, n_right, n_shared, n_left-n_shared, n_right-n_shared))
        for i, j in sorted(assigned.items()):
            k, m = left[i], right[j]
            pairs.append((d, ",".join(sorted(ont[k])), *endpoint_text(k),
                          ",".join(sorted(illumina[m])), *endpoint_text(m),
                          abs(k[0][1]-m[0][1]), abs(k[1][1]-m[1][1]),
                          len(graph[i]), ambiguity[j]))

    a.output_dir.mkdir(parents=True, exist_ok=False)
    summary_columns = ("Distance_bp", "Scope", "ONT_eligible_junctions", "Illumina_eligible_junctions",
                       "Matched_pairs", "ONT_unmatched", "Illumina_unmatched")
    write(a.output_dir/"summary.tsv", summary_columns, counts)
    write(a.output_dir/"junction_matches.tsv",
          ("Distance_bp", "ONT_IDs", "ONT_end1", "ONT_end2", "Illumina_IDs", "Illumina_end1",
           "Illumina_end2", "End1_delta_bp", "End2_delta_bp", "ONT_candidates",
           "Illumina_candidates"), pairs)
    audit_rows = [(key, ont_audit[key], ill_audit[key]) for key in sorted(ont_audit.keys() | ill_audit.keys())]
    write(a.output_dir/"audit.tsv", ("Metric", "ONT", "Illumina"), audit_rows)
    write(a.output_dir/"manta_reconciled_pairs.tsv",
          ("ID1", "ID2", "Local1", "ALT_partner1", "CIPOS1", "Local2", "ALT_partner2", "CIPOS2"),
          ((r.identifier, m.identifier, *endpoint_text((r.local, r.remote)),
            ",".join(map(str, r.cipos)) if r.cipos else ".",
            *endpoint_text((m.local, m.remote)), ",".join(map(str, m.cipos)) if m.cipos else ".")
           for r, m in reconciled))
    write(a.output_dir/"settings.tsv", ("Parameter", "Value"),
          (("Script_version", VERSION), ("ONT_VCF", a.ont.resolve()), ("ONT_sample", a.ont_sample),
           ("Illumina_VCF", a.illumina.resolve()), ("Illumina_sample", a.illumina_sample),
           ("Scope", "PASS BND; both endpoints on chromosomes 1-22,X,Y"),
           ("Distance_bp", ",".join(map(str, a.distance))),
           ("Pairing", "one-to-one maximum cardinality; same chromosome and retained side at both ends"),
           ("Unit", "exact chromosome/coordinate/orientation junction key; sequence not compared"),
           ("Mate_policy", "use reciprocal Manta POS anchors when ALT chromosomes/orientation agree and any offsets are covered by CIPOS; retain fully specified singletons")))

    print("Output:", a.output_dir)
    print("\t".join(summary_columns))
    for row in counts:
        print("\t".join(map(str, row)))
    print("\nMetric\tONT\tIllumina")
    for row in audit_rows:
        print("\t".join(map(str, row)))


if __name__ == "__main__":
    main()
