#!/usr/bin/env python3
"""Summarise completed ONT calls and prepare provisional, per-sample review tables.

The stage reads existing PASS calls and annotations. It does not call variants,
change upstream filters, infer somatic status, or estimate independent SV events.
"""
import argparse
from collections import Counter, defaultdict
import csv
from datetime import datetime, timezone
import gzip
import hashlib
import json
import math
import os
from pathlib import Path
import re
from statistics import median
import sys

VERSION = "1.0.0"
MISSING = {"", ".", "NA", "N/A", "nan", "None"}
ESSENTIAL_SPLICE = {"splice_acceptor_variant", "splice_donor_variant"}
NONCODING = {"5_prime_UTR_variant", "3_prime_UTR_variant",
             "non_coding_transcript_exon_variant", "non_coding_transcript_variant",
             "mature_miRNA_variant", "upstream_gene_variant", "downstream_gene_variant"}
limit = sys.maxsize
while True:
    try:
        csv.field_size_limit(limit)
        break
    except OverflowError:
        limit //= 10

def number(value):
    if value in MISSING:
        return None
    result = float(value)
    if not math.isfinite(result):
        raise ValueError("Non-finite numeric annotation")
    return result

def joined(values):
    return ";".join(sorted(str(x) for x in values if str(x) not in MISSING))

def tokens(text):
    return {v.strip() for v in re.split("[;,]", text) if v.strip() not in MISSING}

def info_values(text):
    return dict(v.split("=", 1) for v in text.split(";") if "=" in v)

def vcf_records(path, sample):
    opener = gzip.open if path.name.endswith(".gz") else open
    csq_fields, found_header = None, False
    with opener(path, "rt", encoding="utf-8") as handle:
        for line in handle:
            if line.startswith("##INFO=<ID=CSQ,"):
                csq_fields = line.split("Format: ", 1)[1].split('"', 1)[0].split("|")
            if line.startswith("#CHROM\t"):
                if line.rstrip("\r\n").split("\t")[9:] != [sample]:
                    raise ValueError(f"Unexpected VCF sample: {path}")
                found_header = True
            if line.startswith("#"):
                continue
            f = line.rstrip("\r\n").split("\t")
            if not found_header or len(f) != 10 or f[6] != "PASS":
                raise ValueError(f"Expected single-sample PASS VCF: {path}")
            format_names, format_values = f[8].split(":"), f[9].split(":")
            if len(format_names) != len(format_values):
                raise ValueError(f"Malformed sample fields: {path}:{f[1]}")
            yield f, info_values(f[7]), dict(zip(format_names, format_values)), csq_fields
    if not found_header:
        raise ValueError(f"VCF sample header missing: {path}")

def table_rows(path, required):
    with path.open(newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if not reader.fieldnames or not required <= set(reader.fieldnames):
            raise ValueError(f"Required TSV columns missing: {path}")
        for row in reader:
            if None in row or any(value is None for value in row.values()):
                raise ValueError(f"Malformed TSV row: {path}")
            yield row

def csq_annotations(info, fields):
    if not fields or info.get("CSQ", ".") in MISSING:
        raise ValueError("Missing VEP CSQ annotation")
    required = {"Consequence", "IMPACT", "BIOTYPE", "PICK", "Gene", "SYMBOL", "MAX_AF"}
    if not required <= set(fields):
        raise ValueError("Required VEP CSQ fields missing")
    result = []
    for entry in info["CSQ"].split(","):
        values = entry.split("|")
        values += [""] * (len(fields) - len(values))
        if len(values) != len(fields):
            raise ValueError("Malformed VEP CSQ entry")
        result.append(dict(zip(fields, values)))
    return result

def annotation_group(entry):
    terms = set(entry["Consequence"].split("&"))
    protein = entry["BIOTYPE"] == "protein_coding"
    if (protein and entry["IMPACT"] == "HIGH") or terms & ESSENTIAL_SPLICE:
        return "P1_coding_HIGH_or_essential_splice"
    if (protein and entry["IMPACT"] == "MODERATE") or any(t.startswith("splice_") for t in terms):
        return "P2_coding_MODERATE_or_other_splice"
    if terms & NONCODING or any("regulatory" in t or t.startswith(("TF_", "TFBS_")) for t in terms):
        return "P3_noncoding_regulatory_UTR_or_gene_proximity"
    return "P4_other_annotation"

def technical_flags(dp, alt_depth, criteria):
    flags = []
    if dp is None:
        flags.append("Read_depth_missing")
    elif dp < criteria["small_variant_depth_review_below"]:
        flags.append("Read_depth_below_review_value")
    if alt_depth is None:
        flags.append("Alternative_read_depth_missing")
    elif alt_depth < criteria["small_variant_alt_depth_review_below"]:
        flags.append("Alternative_read_depth_below_review_value")
    return flags

def small_variants(paths, sample, criteria, gene_evidence, metrics, summaries):
    rows = []
    for kind in ("SNV", "INDEL"):
        keys, depths, fractions, alt_depths = set(), [], [], []
        preferred_rows = {}
        required = {"Chromosome", "Position", "REF", "ALT", "FILTER", "VEP_PICK"}
        for entry in table_rows(paths[kind + "_preferred"], required):
            key = (entry["Chromosome"], entry["Position"], entry["REF"], entry["ALT"])
            if key in preferred_rows or entry["FILTER"] != "PASS" or entry["VEP_PICK"] != "1":
                raise ValueError("Duplicate or unexpected preferred-annotation row")
            preferred_rows[key] = entry
        for index, (f, info, sf, fields) in enumerate(vcf_records(paths[kind], sample), 1):
            key = (f[0], f[1], f[3], f[4])
            if key in keys or "," in f[4]:
                raise ValueError("Expected distinct biallelic small-variant records")
            keys.add(key)
            if key not in preferred_rows:
                raise ValueError("Preferred table and VCF coordinates/alleles differ")
            annotations = csq_annotations(info, fields)
            picks = [entry for entry in annotations if entry["PICK"] == "1"]
            if len(picks) != 1:
                raise ValueError("Expected one preferred annotation per biallelic variant")
            pick = picks[0]
            # All preferred VEP values and caller fields are reconciled with the VCF.
            previous = preferred_rows[key]
            for field in fields:
                column = "VEP_" + field
                if column not in previous or previous[column] != pick.get(field, ""):
                    raise ValueError(f"Preferred VEP value differs: {kind}:{key}:{field}")
            expected = {"QUAL": f[5], "FILTER": f[6], "GT": sf.get("GT", "."),
                        "GQ": sf.get("GQ", "."), "Read_depth": sf.get("DP", "."),
                        "Sample_VAF": sf.get("AF", "."), "Allelic_depths": sf.get("AD", ".")}
            if any(previous.get(name) != value for name, value in expected.items()):
                raise ValueError(f"Preferred read-support/caller field differs: {kind}:{key}")
            uid = f"{kind}:{index:08d}"
            dp, vaf = number(sf.get("DP", ".")), number(sf.get("AF", "."))
            ad = sf.get("AD", ".").split(",")
            alt_depth = number(ad[1]) if len(ad) == 2 else None
            if dp is not None and (dp < 0 or dp != int(dp)):
                raise ValueError("Invalid read depth")
            if alt_depth is not None and (alt_depth < 0 or alt_depth != int(alt_depth)):
                raise ValueError("Invalid alternative read depth")
            if vaf is not None and not 0 <= vaf <= 1:
                raise ValueError("Invalid sample allele fraction")
            observed_af = [number(e["MAX_AF"]) for e in annotations if e["MAX_AF"] not in MISSING]
            if any(not 0 <= af <= 1 for af in observed_af):
                raise ValueError("Invalid population allele frequency")
            max_af = max(observed_af) if observed_af else None
            population = ("Unreported" if max_af is None else
                          "Below_review_frequency" if max_af < criteria["population_frequency_review_at_or_above"]
                          else "At_or_above_review_frequency")
            groups = [annotation_group(e) for e in annotations]
            group = min(groups)
            preferred_group = annotation_group(pick)
            all_terms = set().union(*(set(e["Consequence"].split("&")) for e in annotations))
            flags = technical_flags(dp, alt_depth, criteria)
            symbols = {e["SYMBOL"] for e in annotations if e["SYMBOL"] not in MISSING}
            row = {
                "Record_ID": uid, "Sample": sample, "Variant_type": kind,
                "Chromosome": f[0], "Position": f[1], "REF": f[3], "ALT": f[4],
                "QUAL": f[5], "FILTER": f[6], "GT": sf.get("GT", "."),
                "Read_depth": sf.get("DP", "."), "Sample_VAF": sf.get("AF", "."),
                "Allelic_depths": sf.get("AD", "."),
                "Alternative_read_depth": "" if alt_depth is None else int(alt_depth),
                "Review_group_any_annotation": group, "Review_group_preferred": preferred_group,
                "Review_reason": joined({g for g in groups if not g.startswith("P4")}) or "Other annotation retained",
                "Technical_review_flags": joined(flags),
                "MAX_AF_any_annotation": "" if max_af is None else max_af,
                "Population_context": population,
                "Genes_any_annotation": joined(symbols),
                "Ensembl_gene_IDs_any_annotation": joined({e["Gene"] for e in annotations}),
                "Consequences_any_annotation": joined(all_terms),
                "Preferred_gene_symbol": pick["SYMBOL"], "Preferred_Ensembl_gene_ID": pick["Gene"],
                "Preferred_feature": pick.get("Feature", ""), "Preferred_biotype": pick["BIOTYPE"],
                "Preferred_consequence": pick["Consequence"], "Preferred_impact": pick["IMPACT"],
                "Preferred_HGVSc": pick.get("HGVSc", ""), "Preferred_HGVSp": pick.get("HGVSp", ""),
                "Preferred_MANE_SELECT": pick.get("MANE_SELECT", ""),
                "Preferred_SIFT": pick.get("SIFT", ""), "Preferred_PolyPhen": pick.get("PolyPhen", ""),
                "Preferred_CLIN_SIG": pick.get("CLIN_SIG", ""), "Preferred_SOMATIC": pick.get("SOMATIC", ""),
                "Preferred_Existing_variation": pick.get("Existing_variation", ""),
                "Annotation_count": len(annotations), "Manual_review_status": "Not reviewed",
                "Manual_review_notes": ""}
            rows.append(row)
            for entry in annotations:
                symbol = entry["SYMBOL"]
                if symbol in MISSING:
                    continue
                gene = gene_evidence[symbol]
                gene[kind].add(uid)
                gene["Ensembl_IDs"].add(entry["Gene"])
                gene["HGNC_IDs_VEP"].add(entry.get("HGNC_ID", ""))
                if annotation_group(entry).startswith(("P1", "P2")):
                    gene["small_coding_splice"].add(uid)
            for dimension, values in (
                ("Preferred_impact", {pick["IMPACT"] or "Unspecified"}),
                ("Preferred_biotype", {pick["BIOTYPE"] or "Unspecified"}),
                ("Preferred_consequence", set(pick["Consequence"].split("&"))),
                ("Any_annotation_consequence", all_terms),
                ("Review_group", {group}), ("Population_context", {population})):
                for value in values:
                    summaries[(kind, dimension, value)] += 1
            summaries[(kind, "Technical_review", "Flagged" if flags else "Not_flagged")] += 1
            for collection, value in ((depths, dp), (fractions, vaf), (alt_depths, alt_depth)):
                if value is not None:
                    collection.append(value)
        if keys != set(preferred_rows):
            raise ValueError("Preferred table contains variants absent from its annotated VCF")
        metrics[kind + "_PASS_records"] = len(keys)
        metrics[kind + "_median_DP"] = median(depths) if depths else None
        metrics[kind + "_median_sample_VAF"] = median(fractions) if fractions else None
        metrics[kind + "_median_alternative_read_depth"] = median(alt_depths) if alt_depths else None
    return rows

def meaningful(text):
    if text in MISSING or text.lower() in {"no", "false", "none"}:
        return False
    try:
        return number(text) != 0
    except ValueError:
        return True

def structural_variants(paths, sample, gene_evidence, metrics, summaries):
    rows = {}
    state = {}
    for f, info, sf, _ in vcf_records(paths["SV_PASS"], sample):
        identifier = f[2]
        if identifier in rows or identifier == ".":
            raise ValueError("Missing or duplicate original SV ID")
        rows[identifier] = {
            "Record_ID": identifier, "Sample": sample, "SV_type": info.get("SVTYPE", ""),
            "Chromosome": f[0], "Position": f[1], "END": info.get("END", ""),
            "SVLEN": info.get("SVLEN", ""), "QUAL": f[5], "FILTER": f[6],
            "GT": sf.get("GT", ""), "Sample_AF": sf.get("AF", ""),
            "Supporting_reads_INFO": info.get("SUPPORT", ""),
            "Reference_reads_FORMAT": sf.get("DR", ""), "Alternative_reads_FORMAT": sf.get("DV", ""),
            "Manual_review_status": "Not reviewed", "Manual_review_notes": ""}
        state[identifier] = {"annotation_ids": set(), "gene_symbols": set(), "cds_genes": set(),
                             "regulatory": set(), "classes": set(), "scores": set(),
                             "breakpoint_flags": set(), "population_sources": set(),
                             "population_af": [], "rows": 0}
    row_count, modes, annot_ids = 0, Counter(), set()
    gene_rows = []
    required = {"ID", "AnnotSV_ID", "Annotation_mode", "Gene_name", "Overlapped_CDS_length",
                "RE_gene", "ACMG_class", "AnnotSV_ranking_score", "Tx", "HGNC_gene_ID"}
    selected_fields = ["ID", "AnnotSV_ID", "Annotation_mode", "Gene_name", "HGNC_gene_ID", "NCBI_gene_ID",
                       "Tx", "Tx_version", "Overlapped_CDS_length", "Overlapped_CDS_percent",
                       "Frameshift", "Location", "Location2", "Dist_nearest_SS", "RE_gene",
                       "ACMG_class", "AnnotSV_ranking_score"]
    for annotation in table_rows(paths["AnnotSV"], required):
        original_ids = tokens(annotation["ID"])
        if not original_ids or original_ids - rows.keys():
            raise ValueError("AnnotSV original IDs are missing or absent from the PASS source")
        row_count += 1
        annot_ids.add(annotation["AnnotSV_ID"])
        modes[annotation["Annotation_mode"]] += 1
        if annotation["Annotation_mode"] not in {"full", "split"}:
            raise ValueError("Unexpected AnnotSV annotation mode")
        if annotation["Annotation_mode"] == "split":
            gene_rows.append({name: annotation.get(name, "") for name in selected_fields})
        for identifier in original_ids:
            context = state[identifier]
            context["rows"] += 1
            context["annotation_ids"].add(annotation["AnnotSV_ID"])
            context["regulatory"].update({annotation["RE_gene"]} if annotation["RE_gene"] not in MISSING else set())
            context["classes"].add(annotation["ACMG_class"])
            context["scores"].add(annotation["AnnotSV_ranking_score"])
            # Gene evidence is taken from split rows to avoid interpreting full-row gene lists as transcripts.
            if annotation["Annotation_mode"] == "split":
                symbols = tokens(annotation["Gene_name"])
                context["gene_symbols"].update(symbols)
                cds = number(annotation["Overlapped_CDS_length"])
                if cds is not None and cds < 0:
                    raise ValueError("Negative CDS overlap length")
                if cds is not None and cds > 0:
                    context["cds_genes"].update(symbols)
                for symbol in symbols:
                    gene = gene_evidence[symbol]
                    gene["SV"].add(identifier)
                    # Unparsed identifiers are kept for manual mapping checks.
                    gene["HGNC_IDs_AnnotSV_raw"].add(annotation["HGNC_gene_ID"])
                    if cds is not None and cds > 0:
                        gene["SV_CDS"].add(identifier)
            if annotation["Annotation_mode"] == "full":
                for side in ("left", "right"):
                    for prefix in ("Repeat_coord_", "Gap_", "SegDup_", "ENCODE_blacklist_"):
                        if meaningful(annotation.get(prefix + side, "")):
                            context["breakpoint_flags"].add(prefix + side)
                suffix = {"DEL": "loss", "DUP": "gain", "INS": "ins", "INV": "inv"}.get(rows[identifier]["SV_type"])
                if suffix:
                    context["population_sources"].add(annotation.get("B_" + suffix + "_source", ""))
                    raw = annotation.get("B_" + suffix + "_AFmax", "")
                    if raw not in MISSING:
                        for value in tokens(raw):
                            af = number(value)
                            if af is not None:
                                if not 0 <= af <= 1:
                                    raise ValueError("Invalid AnnotSV overlap frequency")
                                context["population_af"].append(af)
    output = []
    for identifier, row in rows.items():
        context = state[identifier]
        group = ("SV5_annotation_unresolved" if not context["annotation_ids"] else
                 "SV1_CDS_overlap" if context["cds_genes"] else
                 "SV2_gene_overlap_without_recorded_CDS_overlap" if context["gene_symbols"] else
                 "SV3_regulatory_annotation" if context["regulatory"] else
                 "SV4_no_split_gene_or_regulatory_annotation")
        row.update({
            "Annotation_status": "Annotated" if context["annotation_ids"] else "Not represented in AnnotSV",
            "AnnotSV_IDs": joined(context["annotation_ids"]), "Annotation_rows": context["rows"],
            "Gene_symbols_split_rows": joined(context["gene_symbols"]),
            "CDS_overlap_gene_symbols": joined(context["cds_genes"]),
            "Regulatory_gene_annotation_raw": joined(context["regulatory"]),
            "Review_group": group, "Breakpoint_context_review_flags": joined(context["breakpoint_flags"]),
            "Known_benign_overlap_sources": joined(context["population_sources"]),
            "Known_benign_overlap_AFmax": max(context["population_af"]) if context["population_af"] else "",
            "ACMG_classes_context_only": joined(context["classes"]),
            "AnnotSV_scores_context_only": joined(context["scores"])})
        output.append(row)
        summaries[("SV", "SV_type", row["SV_type"])] += 1
        summaries[("SV", "Review_group", group)] += 1
        summaries[("SV", "Annotation_status", row["Annotation_status"])] += 1
    metrics.update({"SV_PASS_records": len(rows), "AnnotSV_rows": row_count,
                    "AnnotSV_full_rows": modes["full"], "AnnotSV_split_rows": modes["split"],
                    "Distinct_AnnotSV_IDs": len(annot_ids),
                    "SV_original_IDs_annotated": sum(bool(v["annotation_ids"]) for v in state.values()),
                    "SV_original_IDs_unannotated": sum(not v["annotation_ids"] for v in state.values())})
    return output, gene_rows

def write_table(path, rows, columns=None):
    if columns is None:
        if not rows:
            raise ValueError("Explicit columns required for an empty table")
        columns = list(rows[0])
    with path.open("x", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)

def provenance(path):
    checksum = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            checksum.update(block)
    return {"path": str(path), "size_bytes": path.stat().st_size, "sha256": checksum.hexdigest()}

def gene_rows(evidence):
    result = []
    for symbol, gene in sorted(evidence.items()):
        snv, indel, sv = gene["SNV"], gene["INDEL"], gene["SV"]
        cross = bool((snv or indel) and sv)
        result.append({
            "Gene_symbol_exact_match": symbol, "SNV_records_any_annotation": len(snv),
            "INDEL_records_any_annotation": len(indel), "SV_original_records_gene_overlap": len(sv),
            "Small_records_coding_or_splice_review": len(gene["small_coding_splice"]),
            "SV_original_records_CDS_overlap": len(gene["SV_CDS"]),
            "Small_and_SV_gene_annotations_present": "Yes" if cross else "No",
            "Ensembl_gene_IDs": joined(gene["Ensembl_IDs"]),
            "HGNC_IDs_VEP": joined(gene["HGNC_IDs_VEP"]),
            "HGNC_IDs_AnnotSV_raw": joined(gene["HGNC_IDs_AnnotSV_raw"]),
            "Small_record_IDs": joined(snv | indel), "SV_original_record_IDs": joined(sv),
            "Identifier_mapping_status": "Exact symbol grouping; identifiers retained for review",
            "Manual_review_status": "Not reviewed", "Manual_review_notes": ""})
    return result

def run(args):
    sample, ont = args.sample, args.ont.expanduser().resolve()
    annotations = ont / "annotations"
    paths = {"SV_PASS": ont / "variants" / f"{sample}_ONT_sniffles2_PASS.vcf",
             "AnnotSV": annotations / f"{sample}_ONT_sniffles2_PASS_AnnotSV_corrected.tsv"}
    for kind in ("SNV", "INDEL"):
        prefix = f"{sample}_ONT_clairs_to_{kind}_PASS_VEP"
        paths[kind] = annotations / (prefix + ".vcf.gz")
        paths[kind + "_preferred"] = annotations / (prefix + "_preferred_annotations.tsv")
    for path in paths.values():
        if not path.is_file() or path.stat().st_size == 0:
            raise ValueError(f"Required input missing or empty: {path}")
    criteria = json.loads(args.criteria.read_text())
    if not isinstance(criteria["small_variant_depth_review_below"], int) or criteria["small_variant_depth_review_below"] < 0:
        raise ValueError("Invalid depth review value")
    if not isinstance(criteria["small_variant_alt_depth_review_below"], int) or criteria["small_variant_alt_depth_review_below"] < 0:
        raise ValueError("Invalid alternative-depth review value")
    if not 0 < criteria["population_frequency_review_at_or_above"] <= 1:
        raise ValueError("Invalid population review value")
    original_stats = {name: (path.stat().st_size, path.stat().st_mtime_ns) for name, path in paths.items()}
    evidence = defaultdict(lambda: defaultdict(set))
    metrics, summaries = {}, Counter()
    print("Reading completed small-variant outputs...", flush=True)
    small = small_variants(paths, sample, criteria, evidence, metrics, summaries)
    print("Reconciling structural variants and AnnotSV rows...", flush=True)
    sv, sv_gene_rows = structural_variants(paths, sample, evidence, metrics, summaries)
    # The MG63-specific counts are a guard against selecting a different analysis.
    if sample == "MG63_P5":
        expected = {"SNV_PASS_records": 31396, "INDEL_PASS_records": 33217, "SV_PASS_records": 22210,
                    "AnnotSV_rows": 44572, "SV_original_IDs_annotated": 21581,
                    "SV_original_IDs_unannotated": 629}
        if any(metrics[name] != count for name, count in expected.items()):
            raise ValueError("MG63_P5 input counts differ from the confirmed run; inspect the selected inputs")
    for name, path in paths.items():
        if original_stats[name] != (path.stat().st_size, path.stat().st_mtime_ns):
            raise ValueError("An input changed during processing")
    small.sort(key=lambda r: (r["Review_group_any_annotation"], bool(r["Technical_review_flags"]),
                              {"Below_review_frequency": 0, "Unreported": 1, "At_or_above_review_frequency": 2}[r["Population_context"]],
                              r["Variant_type"], r["Chromosome"], int(r["Position"])))
    sv.sort(key=lambda r: (r["Review_group"], r["Chromosome"], int(r["Position"]), r["Record_ID"]))
    genes = gene_rows(evidence)
    out = args.output.expanduser().resolve() if args.output else ont / "summaries" / f"{sample}_ONT_variant_review"
    if out.exists():
        raise FileExistsError(f"Existing results retained: {out}")
    # No output directory is created until all analytical inputs have passed the checks.
    out.mkdir(parents=True, exist_ok=False)
    try:
        write_table(out / "small_variants_all_review.tsv", small)
        small_cols = list(small[0]) if small else ["Record_ID"]
        write_table(out / "small_variants_coding_splice_review.tsv",
                    [r for r in small if r["Review_group_any_annotation"].startswith(("P1", "P2"))], small_cols)
        write_table(out / "small_variants_noncoding_review.tsv",
                    [r for r in small if r["Review_group_any_annotation"].startswith("P3")], small_cols)
        write_table(out / "structural_variants_all_review.tsv", sv)
        sv_cols = list(sv[0]) if sv else ["Record_ID"]
        write_table(out / "structural_variants_annotation_unresolved.tsv",
                    [r for r in sv if r["Annotation_status"] != "Annotated"], sv_cols)
        write_table(out / "structural_variants_gene_regulatory_review.tsv",
                    [r for r in sv if r["Review_group"].startswith(("SV1", "SV2", "SV3"))], sv_cols)
        gene_annotation_columns = ["ID", "AnnotSV_ID", "Annotation_mode", "Gene_name", "HGNC_gene_ID", "NCBI_gene_ID",
                                   "Tx", "Tx_version", "Overlapped_CDS_length", "Overlapped_CDS_percent",
                                   "Frameshift", "Location", "Location2", "Dist_nearest_SS", "RE_gene",
                                   "ACMG_class", "AnnotSV_ranking_score"]
        write_table(out / "structural_variant_gene_annotation_context.tsv", sv_gene_rows, gene_annotation_columns)
        gene_cols = list(genes[0]) if genes else ["Gene_symbol_exact_match"]
        write_table(out / "gene_evidence_summary.tsv", genes, gene_cols)
        write_table(out / "genes_with_small_and_structural_annotations.tsv",
                    [r for r in genes if r["Small_and_SV_gene_annotations_present"] == "Yes"], gene_cols)
        summary_rows = [{"Variant_class": kind, "Summary": dimension, "Category": category, "Record_count": count}
                        for (kind, dimension, category), count in sorted(summaries.items())]
        write_table(out / "variant_category_counts.tsv", summary_rows,
                    ["Variant_class", "Summary", "Category", "Record_count"])
        write_table(out / "sample_metrics.tsv",
                    [{"Metric": key, "Value": "" if value is None else value} for key, value in metrics.items()])
        report = [
            f"# {sample}: ONT variant summary and provisional review", "",
            "| Input | PASS records |", "|---|---:|",
            f"| Structural variants | {metrics['SV_PASS_records']:,} |",
            f"| SNVs | {metrics['SNV_PASS_records']:,} |",
            f"| Small indels | {metrics['INDEL_PASS_records']:,} |", "",
            f"AnnotSV represented {metrics['SV_original_IDs_annotated']:,} original SV IDs; "
            f"{metrics['SV_original_IDs_unannotated']:,} are retained in the unresolved-annotation table.",
            f"AnnotSV generated {metrics['AnnotSV_rows']:,} rows. These are annotation rows, not independent SV events.", "",
            "Small-variant categories use all existing CSQ entries, with preferred consequences reported separately. "
            "One record is counted once per consequence category or gene; categories can overlap.", "",
            "Read depth below the configured review value, low alternative-read support and population-frequency "
            "context are review flags. They do not remove variants or change caller filters.",
            "Unreported population frequency is not interpreted as zero frequency or proof of rarity.", "",
            "Gene tables group exact gene symbols and preserve Ensembl/HGNC identifiers for mapping review. "
            "Small/SV gene co-occurrence does not establish independent validation, a shared mechanism or biomarker relevance.", "",
            "The summaries cover this sample alone. Clinical AnnotSV classes and VEP database labels remain contextual "
            "annotations; somatic origin, pathogenicity and biomarker status have not been validated.", "",
            "All manual-review fields initially read 'Not reviewed'. COMPLETE.txt indicates successful generation, "
            "not completion of biological candidate assessment.", ""]
        (out / "sample_summary.md").write_text("\n".join(report))
        metadata = {"status": "completed", "stage_version": VERSION, "sample": sample,
                    "created_utc": datetime.now(timezone.utc).isoformat(), "python": sys.version,
                    "criteria": criteria, "metrics": metrics,
                    "inputs": {name: provenance(path) for name, path in paths.items()},
                    "script_sha256": provenance(Path(__file__).resolve())["sha256"]}
        (out / "run_manifest.json").write_text(json.dumps(metadata, indent=2) + "\n")
        (out / "criteria_used.json").write_text(json.dumps(criteria, indent=2) + "\n")
        (out / "COMPLETE.txt").write_text("Review tables generated successfully. Manual candidate review remains pending.\n")
    except Exception as error:
        (out / "FAILED.txt").write_text(str(error) + "\n")
        raise
    print("\nSUMMARY STAGE COMPLETED")
    for label in ("SV_PASS_records", "SNV_PASS_records", "INDEL_PASS_records", "SV_original_IDs_unannotated"):
        print(f"{label}: {metrics[label]}")
    print("Coding/splice review records:", sum(r["Review_group_any_annotation"].startswith(("P1", "P2")) for r in small))
    print("Non-coding review records:", sum(r["Review_group_any_annotation"].startswith("P3") for r in small))
    print("Genes with small/SV annotations:", sum(r["Small_and_SV_gene_annotations_present"] == "Yes" for r in genes))
    print("Output directory:", out)
    print("Manual review is pending. Original calls and annotations remain unchanged.")

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sample", required=True)
    parser.add_argument("--ont", required=True, type=Path)
    parser.add_argument("--criteria", required=True, type=Path)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    try:
        run(args)
    except (OSError, ValueError, KeyError, csv.Error) as error:
        print("STAGE FAILED:", error, file=sys.stderr)
        return 1
    return 0

if __name__ == "__main__":
    sys.exit(main())

