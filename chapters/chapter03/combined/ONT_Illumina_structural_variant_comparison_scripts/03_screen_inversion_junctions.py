#!/usr/bin/env python3
"""Screen ONT INV calls for nearby complementary Manta BND orientations."""
import argparse
from collections import Counter, defaultdict
import gzip
from pathlib import Path
import runpy


def read_inversions(path, sample, primary):
    opener = gzip.open if path.suffix == ".gz" else open
    observed = None
    audit = Counter()
    calls = []
    with opener(path, "rt") as stream:
        for line in stream:
            if line.startswith("#CHROM\t"):
                observed = line.rstrip("\r\n").split("\t")[9:]
                if observed != [sample]:
                    raise ValueError(f"{path}: expected {sample}, found {observed}")
            if line.startswith("#"):
                continue
            chrom, pos, ident, _, _, _, status, info = line.rstrip("\r\n").split("\t", 8)[:8]
            tags = dict(item.partition("=")[::2] for item in info.split(";"))
            if status != "PASS" or tags.get("SVTYPE") != "INV":
                continue
            audit["PASS_ONT_INV"] += 1
            chrom = chrom.removeprefix("chr")
            if chrom not in primary:
                audit["non_primary"] += 1
                continue
            try:
                start, end, length = int(pos), int(tags["END"]), abs(int(tags["SVLEN"]))
            except (KeyError, ValueError):
                audit["missing_or_invalid_end_or_length"] += 1
                continue
            if start < 1 or end <= start:
                audit["invalid_coordinates"] += 1
            elif length < 50:
                audit["below_minimum_length"] += 1
            else:
                calls.append((chrom, start, end, ident))
    if observed is None:
        raise ValueError(f"{path}: no VCF sample header")
    audit["eligible_ONT_INV"] = len(calls)
    return sorted(calls), audit


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--ont", type=Path, required=True)
    p.add_argument("--ont-sample", required=True)
    p.add_argument("--illumina", type=Path, required=True)
    p.add_argument("--illumina-sample", required=True)
    p.add_argument("--output-dir", type=Path, required=True)
    a = p.parse_args()
    if a.output_dir.exists():
        p.error("Choose a new output directory.")
    try:
        helpers = runpy.run_path(str(Path(__file__).with_name("02_compare_bnd_sv_v2.py")))
        if helpers.get("VERSION") != "2.0":
            raise ValueError("This screen requires BND reconciliation version 2.0.")
        write = runpy.run_path(str(Path(__file__).with_name("01_compare_simple_sv.py")))["write_table"]
        calls, audit = read_inversions(a.ont, a.ont_sample, helpers["PRIMARY"])
        junctions, _, _ = helpers["read_calls"](a.illumina, a.illumina_sample, True)
    except (OSError, ValueError) as exc:
        p.exit(1, f"ERROR: {exc}\n")

    candidates = defaultdict(list)
    for left, right in sorted(junctions):
        if left[0] == right[0] and left[2] == right[2]:
            candidates[left[0]].append((left, right))
    audit["eligible_Manta_same_side_intrachromosomal_junctions"] = sum(map(len, candidates.values()))

    columns = ("Distance_bp", "ONT_INV_eligible", "Neither_orientation", "One_orientation",
               "Both_orientations", "Manta_keys_matching_multiple_ONT_INV")
    summaries, per_inv, details = [], [], []
    for distance in (500, 100):
        counts, uses = Counter(), Counter()
        for chrom, start, end, ident in calls:
            hits = [(left, right) for left, right in candidates[chrom]
                    if abs(start-left[1]) <= distance and abs(end-right[1]) <= distance]
            uses.update(hits)
            orientation = Counter(left[2] for left, _ in hits)
            counts[len(orientation)] += 1
            per_inv.append((distance, ident, "chr"+chrom, start, end,
                            orientation["L"], orientation["R"]))
            for left, right in hits:
                details.append((distance, ident, "chr"+chrom, start, end,
                                left[2]+right[2], left[1], right[1],
                                ",".join(sorted(junctions[(left, right)]))))
        summaries.append((distance, len(calls), counts[0], counts[1], counts[2],
                          sum(n > 1 for n in uses.values())))

    a.output_dir.mkdir(parents=True, exist_ok=False)
    write(a.output_dir/"summary.tsv", columns, summaries)
    write(a.output_dir/"audit.tsv", ("Metric", "Count"), sorted(audit.items()))
    write(a.output_dir/"per_inversion.tsv",
          ("Distance_bp", "ONT_ID", "Chrom", "ONT_POS", "ONT_END", "LL_candidates", "RR_candidates"), per_inv)
    write(a.output_dir/"candidate_junctions.tsv",
          ("Distance_bp", "ONT_ID", "Chrom", "ONT_POS", "ONT_END", "Manta_retained_sides",
           "Manta_pos1", "Manta_pos2", "Manta_IDs"), details)
    write(a.output_dir/"settings.tsv", ("Parameter", "Value"),
          (("ONT_VCF", a.ont.resolve()), ("ONT_sample", a.ont_sample),
           ("Illumina_VCF", a.illumina.resolve()), ("Illumina_sample", a.illumina_sample),
           ("BND_reconciliation_version", helpers["VERSION"]),
           ("Scope", "PASS ONT INV >=50 bp; primary chromosomes 1-22,X,Y"),
           ("Distance_bp", "500,100 at each endpoint"),
           ("Unit", "ONT inversion record; no one-to-one assignment or phasing"),
           ("Orientation", "Manta BND, LL or RR retained sides, same chromosome")))
    print("Output:", a.output_dir)
    print("\t".join(columns))
    for row in summaries:
        print("\t".join(map(str, row)))


if __name__ == "__main__":
    main()
