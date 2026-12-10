"""Join the final environmental classifications, completeness estimates and read-support measurements."""
import argparse
import csv
import io
from pathlib import Path
from zipfile import ZipFile

def table(archive, name):
    with archive.open(name) as raw, io.TextIOWrapper(raw, encoding="utf-8", newline="") as stream:
        yield from csv.DictReader(stream, delimiter="\t")

def catalog(report, breadth_path, output):
    coverage = {}
    lengths = {}
    with breadth_path.open(newline="") as stream:
        for row in csv.DictReader(stream, delimiter="\t"):
            key = row["group"], row["exact_representative"]
            length = int(row["length_nt"])
            if lengths.setdefault(key, length) != length:
                raise ValueError(f"Inconsistent length for {key}")
            coverage[key] = max(coverage.get(key, 0), float(row["breadth_pct"]))
    seen = set()
    records = []
    with ZipFile(report) as z:
        quality = {(r["group"], r["contig"]):r for r in table(z,"checkv.tsv")}
        for r in table(z, "independent_comparison.tsv"):
            key = r["group"], r["contig"]
            if key in seen:
                raise ValueError(f"Repeated representative {key}")
            seen.add(key)
            q = quality.get(key,{})
            records.append(dict(group=key[0],exact_representative=key[1],length_nt=lengths[key],
                vConTACT3_family=r["vcontact_family"],geNomad_lineage=r["genomad_lineage"] or "No whole-contig call",
                geNomad_family=r["genomad_family"] or "No whole-contig call",family_comparison=r["comparison"],
                max_single_library_read_breadth_pct=coverage[key],CheckV_quality=q.get("quality","Not assessed"),
                CheckV_completeness_pct=q.get("completeness_pct","NA"),CheckV_method=q.get("method","NA")))
    if seen != lengths.keys() or not quality.keys() <= seen:
        raise ValueError("Taxonomy and read-support catalogs differ")
    with output.open("w", newline="") as stream:
        writer=csv.DictWriter(stream,records[0].keys(),delimiter="\t",lineterminator="\n")
        writer.writeheader()
        writer.writerows(records)

if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("report",type=Path)
    parser.add_argument("read_breadth",type=Path)
    parser.add_argument("output",type=Path)
    args=parser.parse_args()
    catalog(args.report,args.read_breadth,args.output)
