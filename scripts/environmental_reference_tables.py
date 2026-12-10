"""Write Tables S12, S12d and S12e from versioned-reference BLAST exports and Table S4."""
import argparse
import csv
from collections import defaultdict
from itertools import groupby
from pathlib import Path

COMPARISONS = [
    ("Bulk", "KY487799.1", "BLASTN", "nt"),
    ("Eremophila", "MH939450.1", "BLASTN", "nt"),
    ("Eremophila", "AUM61932.1", "BLASTX", "aa"),
]
S12 = "assembly sample query query_length_nt match_type reference reference_length reference_unit min_identity_pct aligned_reference_positions reference_breadth_pct measurement figure_3c"
DETAIL = "sample reference query query_length_nt search unit reference_length identity_pct alignment_columns identical mismatched gap_columns query_start_nt query_end_nt reference_start reference_end E_value bit_score query_frame paired_reference_positions"
INTERVAL = "sample reference query reference_unit reference_length reference_begin reference_end"


def write(path, header, records):
    with path.open("w", newline="") as out:
        writer = csv.writer(out, delimiter="\t", lineterminator="\n")
        writer.writerow(header.split())
        writer.writerows(records)


def covered_positions(query, subject, begin, end):
    step = 1 if begin <= end else -1
    point = begin
    covered = set()
    for query_base, subject_base in zip(query, subject, strict=True):
        if subject_base != "-":
            if query_base != "-":
                covered.add(point)
            point += step
    if point != end + step:
        raise ValueError("Aligned subject and coordinates disagree")
    return covered


def build_tables(alignments, benchmark, output):
    output.mkdir(parents=True, exist_ok=True)
    summary, detail, intervals = [], [], []
    with benchmark.open() as source:
        for row in csv.DictReader(source, delimiter="\t"):
            for cutoff in (80, 90, 95, 99, 100):
                summary.append([row["assembler"], "Post-enrichment control", "All contigs",
                                "NA", "BLASTN", "NC_004607.1", 2751, "nt", cutoff,
                                row[f"covered_reference_positions_at_{cutoff}pct_identity"],
                                row[f"reference_breadth_pct_at_{cutoff}pct_identity"],
                                "Union across contigs at the stated identity and alignment length ≥50 nt", "NA"])
    for sample, accession, program, unit in COMPARISONS:
        points = defaultdict(set)
        scores, query_lengths, ref_lengths = {}, {}, set()
        with (alignments / f"{accession}.tsv").open() as source:
            for r in csv.reader(source, delimiter="\t"):
                (q, qlen, subject, slen, identity, length, nident, mismatch, gaps,
                 qs, qe, ss, se, expect, score, frame, qaln, saln) = r
                if subject != accession or len(qaln) != int(length) or float(expect) > 1e-5:
                    raise ValueError(f"Unexpected alignment for {q} against {subject}")
                covered = covered_positions(qaln, saln, int(ss), int(se))
                points[q].update(covered)
                ref_lengths.add(int(slen))
                query_lengths[q] = int(qlen)
                scores[q] = max(float(score), scores.get(q, 0))
                detail.append([sample, accession, q, qlen, program, unit, slen, identity, length,
                               nident, mismatch, gaps, qs, qe, ss, se, expect, score, frame, len(covered)])
        if not points:
            continue
        if len(ref_lengths) != 1:
            raise ValueError(f"Inconsistent reference length for {accession}")
        ref_length = ref_lengths.pop()
        for q in sorted(points, key=lambda q: (-scores[q], q)):
            covered = sorted(points[q])
            selected = scores[q] == max(scores.values())
            summary.append(["Merged SPAdes", sample, q, query_lengths[q], program, accession, ref_length,
                            unit, "NA", len(covered), f"{100*len(covered)/ref_length:.4f}",
                            "Distinct reference positions paired with query residues across HSPs with E ≤ 1e-5",
                            "yes" if selected else "no"])
            for _, stretch in groupby(enumerate(covered), key=lambda v: v[1] - v[0]):
                run = [value for _, value in stretch]
                intervals.append([sample, accession, q, unit, ref_length, run[0], run[-1]])
    write(output / "Table_S12_Reference_comparisons.tsv", S12, summary)
    write(output / "Table_S12d_Environmental_alignments.tsv", DETAIL, detail)
    write(output / "Table_S12e_Environmental_intervals.tsv", INTERVAL, intervals)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("alignments", type=Path, help="Directory containing the three accession-named BLAST tables")
    parser.add_argument("--benchmark", type=Path, required=True, help="Table S4")
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    build_tables(args.alignments, args.benchmark, args.output)
