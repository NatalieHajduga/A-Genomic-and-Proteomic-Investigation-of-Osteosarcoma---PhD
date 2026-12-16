import json
from pathlib import Path
import re

from docx import Document


inputs = Path("ch5_sv_inputs")
data = json.loads(Path("ch5_overlap_data.json").read_text())
appendix = Document(inputs / "Chapter_3_Appendix_Tables.docx")
chapter = Document(next(inputs.glob("Chapter 3*.docx")))
cells = ["MG-63", "U2OS", "SaOS-2", "HOS", "hFOB 1.19"]


def table_rows(table):
    return [[c.text.strip() for c in row.cells] for row in table.rows]


def measures(rows):
    return {row[0]: [int(value.replace(",", "")) for value in row[1:]] for row in rows}


simple_table, bnd_table, inversion_table = map(table_rows, appendix.tables[:3])
assert simple_table[0][1:] == bnd_table[0][1:] == inversion_table[0][1:] == cells
simple = {"Deletion": measures(simple_table[2:10]), "Duplication": measures(simple_table[11:19]),
          "Insertion": measures(simple_table[20:28])}
bnd = measures(bnd_table[1:])
inversion = {500: measures(inversion_table[3:7]), 100: measures(inversion_table[8:12])}
inversion_eligible = measures(inversion_table[1:2])["Eligible ONT inversions"]

details = []
support = []
for tolerance in (500, 100):
    for class_name, category in simple.items():
        for i, cell in enumerate(cells):
            ont = category["Eligible ONT calls"][i]
            illumina = category["Eligible Illumina calls"][i]
            paired = category[f"Matched pairs, {tolerance} bp"][i]
            assert ont - paired == category[f"Unmatched ONT calls, {tolerance} bp"][i]
            assert illumina - paired == category[f"Unmatched Illumina calls, {tolerance} bp"][i]
            details.append([tolerance, class_name, cell, ont, illumina, paired, "Appendix Table A1"])
    for i, cell in enumerate(cells):
        ont = bnd["Eligible ONT junctions"][i]
        illumina = bnd["Eligible Illumina junctions"][i]
        paired = bnd[f"Matched junctions, {tolerance} bp"][i]
        assert ont - paired == bnd[f"Unmatched ONT, {tolerance} bp"][i]
        assert illumina - paired == bnd[f"Unmatched Illumina, {tolerance} bp"][i]
        details.append([tolerance, "Interchromosomal junction", cell, ont, illumina, paired, "Appendix Table A2"])
        counts = [inversion[tolerance][label][i] for label in (
            "Neither LL nor RR", "LL only or RR only", "Both LL and RR",
            "Manta junctions matching multiple ONT inversions",
        )]
        assert sum(counts[:3]) == inversion_eligible[i]
        support.append([tolerance, cell, inversion_eligible[i], *counts, "Appendix Table A3"])

simple_totals = {(tolerance, cell): sum(paired for t, sv, name, _, _, paired, _ in details
                 if t == tolerance and name == cell and sv in simple)
                 for tolerance in (500, 100) for cell in cells}
chapter_tables = [table_rows(table) for table in chapter.tables]
chapter_simple = next(table for table in chapter_tables if table[0][0] == "Matched call pairs")
chapter_bnd = next(table for table in chapter_tables if table[0][0] == "Interchromosomal BND junctions")
chapter_inversions = next(table for table in chapter_tables if table[0][:2] == ["Breakpoint tolerance", "Illumina junction support"])
assert chapter_simple[0][1:] == chapter_bnd[0][1:] == chapter_inversions[0][2:] == cells[:4]
for tolerance in (500, 100):
    assert [simple_totals[tolerance, cell] for cell in cells[:4]] == measures(chapter_simple[-2:])[f"Total, {tolerance} bp"]
    observed_bnd = [r[5] for r in details if r[0] == tolerance and r[1] == "Interchromosomal junction" and r[2] in cells[:4]]
    assert observed_bnd == measures(chapter_bnd[1:])[f"Matched junctions at {tolerance} bp"]
    assert [r[5] for r in support if r[0] == tolerance and r[1] in cells[:4]] == [
        int(value) for value in next(r[2:] for r in chapter_inversions if r[:2] == [f"{tolerance} bp", "Both LL and RR"])
    ]

# The chapter documents these events with explicit locus or read evidence.
cases = [
    ("HOS", "9p21 deletion", "chr9, 442,585 bp", ("CDKN2A", "CDKN2B", "MTAP"),
     "Independent Sniffles2 and Manta calls. Manta left breakpoint 2 bp upstream, with the same right breakpoint. Both passages had reduced depth across the interval.",
     "Chapter 3, Figure 3-3 and accompanying results"),
    ("U2OS", "ATRX deletion", "chrX, 112,459 bp", ("ATRX",),
     "ONT reads resolved the junction. Illumina depth and 11 linking read pairs supported local copy loss in the later passage.",
     "Chapter 3, Figure 3-5 and accompanying results"),
    ("SaOS-2", "TP53 deletion", "chr17, 54,898 bp", ("TP53",),
     "ONT and Illumina depth supported loss across the reported interval. Five Illumina read pairs linked the flanks. Exact breakpoints remained unresolved.",
     "Chapter 3, Figure 3-6 and accompanying results"),
    ("MG-63", "TP53–VAV1 rearrangement", "chr17:7,679,306 and chr19:6,854,380", ("TP53", "VAV1"),
     "ONT split reads resolved the junction. Illumina read pairs linked the loci. Genomic evidence supports a rearrangement, and fusion expression requires separate evidence.",
     "Chapter 3, Figure 3-4 and accompanying results"),
    ("MG-63", "MYC region duplication-type junction", "chr8:111,387,546–129,565,124", ("MYC",),
     "ONT junction and depth evidence. Depth varied within the interval. Chapter 3 did not report a corresponding Illumina call for this example.",
     "Chapter 3, ONT structural results and discussion"),
]
reviewed = {"CDKN2A": ("P42771", "Q8N726"), "CDKN2B": ("P42772",), "MTAP": ("Q13126",),
            "ATRX": ("P46100",), "TP53": ("P04637",), "VAV1": ("P15498",), "MYC": ("P01106",)}


def group_accessions(group):
    return {re.sub(r"(?:-\d+)?(?:\.\d+)?$", "", acc.strip()) for acc in group.split(";")}


screen = []
case_rows = []
for cell, event, locus, genes, genomic_evidence, source in cases:
    groups = [row for row in data["inventory"] if row["cell"] == cell]
    eligible = [row for row in groups if row["retained"]]
    case_rows.append([cell, event, locus, ", ".join(genes), genomic_evidence, source])
    for symbol in genes:
        def check(rows):
            labels = sum(row["label"].casefold() == symbol.casefold() for row in rows)
            accessions = sum(bool(group_accessions(row["group"]).intersection(reviewed[symbol])) for row in rows)
            return labels, accessions

        screen.append([cell, event, symbol, "; ".join(reviewed[symbol]), len(eligible), *check(eligible), *check(groups)])

assert len(details) == 40 and len(support) == 10 and len(screen) == 8
assert all(not any(row[5:]) for row in screen)
data["sv"] = {"details": details, "inversions": support, "cases": case_rows, "screen": screen}
Path("ch5_with_sv_data.json").write_text(json.dumps(data, ensure_ascii=False, allow_nan=False))
print(f"Selected events: {len(case_rows)}. Cell line–gene checks: {len(screen)}. Matches: {sum(row[5] + row[6] for row in screen)}.")
for tolerance in (500, 100):
    print(tolerance, sum(simple_totals[tolerance, cell] for cell in cells[:4]),
          sum(r[5] for r in details if r[0] == tolerance and r[1] == "Interchromosomal junction" and r[2] in cells[:4]),
          sum(r[5] for r in support if r[0] == tolerance and r[1] in cells[:4]))
