"""Render publication Figures 3 and 4 from the accompanying tabular measurements."""
import argparse
import csv
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import PowerNorm
import numpy as np

GROUPS = ["Bulk", "Calliandra", "Eremophila", "Hesperaloe", "PageSprings", "Whipstone"]

def read(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))

def save(fig, output, name):
    for ext in ("pdf", "png"):
        fig.savefig(output / f"{name}.{ext}", dpi=320, bbox_inches="tight", facecolor="white")
    plt.close(fig)

def families(data, output):
    methods = [("vcontact", "vConTACT3"), ("genomad", "geNomad")]
    counts = {}
    for slug, label in methods:
        for row in read(data / f"named_viral_families_{slug}.tsv"):
            counts[label, row["family"], row["group"]] = int(row["exact_representatives"])
    taxa = sorted({family for _, family, _ in counts})
    fig, axes = plt.subplots(1, 2, figsize=(10.1, 6.0), sharey=True)
    norm = PowerNorm(0.35, vmin=0, vmax=max(counts.values()))
    for ax, (slug, label), panel in zip(axes, methods, "ab"):
        arr = np.array([[counts.get((label, taxon, g), 0) for g in GROUPS] for taxon in taxa])
        ax.imshow(arr, cmap="Blues", norm=norm, aspect="auto")
        ax.set_title(f"({panel}) {label}   ·   {arr.sum():,} assignments", loc="left", fontsize=11)
        ax.set_yticks(range(len(taxa)), taxa)
        ax.set_xticks(range(6), [g.replace("PageSprings","Page Springs") for g in GROUPS],
                      rotation=48, ha="right", rotation_mode="anchor")
        for i, values in enumerate(arr):
            for j, value in enumerate(values):
                ax.text(j, i, f"{value:,}", ha="center", va="center", fontsize=8,
                        color="white" if norm(value) > 0.55 else "#283c4c")
        ax.tick_params(length=0, labelsize=9)
        for edge in ax.spines.values():
            edge.set_visible(False)
    fig.subplots_adjust(left=.19,right=.99,bottom=.22,wspace=.08)
    save(fig, output, "Figure_4_Family_assignments")

def references(data, output):
    records = read(data / "Table_S12_Reference_comparisons.tsv")
    control = { (r["assembly"], int(r["min_identity_pct"])):float(r["reference_breadth_pct"])
                for r in records if r["sample"] == "Post-enrichment control" }
    fig, (ax, locus, field) = plt.subplots(3,1,figsize=(8.2,7.55),gridspec_kw={"height_ratios":[2,1.05,1.75]})
    methods = ["PenguiN","MEGAHIT","metaSPAdes","metaviralSPAdes"]
    for j, (cut,color) in enumerate([(90,"#315c81"),(95,"#c17835")]):
        values=[control[m,cut] for m in methods]
        bars=ax.barh(np.arange(4)+(j-.5)*.33,values,height=.31,color=color,label=f"≥{cut}% identity")
        ax.bar_label(bars,labels=[f"{v:.2f}%" if v else "0%" for v in values],padding=3,fontsize=8)
    ax.set_yticks(range(4),methods);ax.invert_yaxis();ax.set_xlim(0,112)
    ax.set_xlabel("Distinct reference positions covered (%)");ax.legend(loc="lower right",frameon=False,fontsize=8)
    ax.set_title("(a) Post-enrichment control · 2,751-nt reference",loc="left",fontsize=11)
    ax.spines[["right","top"]].set_visible(False)
    intervals = read(data / "Table_S12c_Control_intervals.tsv")
    for y, (cut, color) in enumerate([(90,"#315c81"),(95,"#c17835")]):
        by_query = {}
        for row in intervals:
            if int(row["min_identity_pct"]) == cut and row["assembler"] == "penguin":
                by_query.setdefault(row["query"],[]).append((int(row["reference_begin"]),int(row["reference_end"])))
        query = max(sorted(by_query), key=lambda q:sum(hi-lo+1 for lo,hi in by_query[q]))
        regions=by_query[query]
        total=sum(b-a+1 for a,b in regions)
        locus.hlines(y,1,2751,color="#d9dfe4",lw=5)
        locus.hlines([y]*len(regions),[a-.5 for a,b in regions],[b+.5 for a,b in regions],color=color,lw=6)
        locus.text(2800,y,f"{total:,} nt ({100*total/2751:.2f}%)",va="center",fontsize=8)
        locus.text(-50,y,f"{query.split('_')[-1].lstrip('0')}  ·  ≥{cut}%",ha="right",va="center",fontsize=8)
    locus.set(xlim=(0,3700),ylim=(1.5,-.5),yticks=[],xticks=[1,1000,2000,2751],xlabel="Reference coordinate (nt)")
    locus.set_title("(b) Individual control contigs with greatest reference breadth",loc="left",fontsize=11)
    locus.spines[["right","top","left"]].set_visible(False)
    selected = [row for row in records if row["figure_3c"] == "yes"]
    ranges = read(data / "Table_S12e_Environmental_intervals.tsv")
    labels = []
    for y, row in enumerate(selected):
        ident = row["query"]
        length = int(row["reference_length"])
        unit = row["reference_unit"]
        segments = [r for r in ranges if r["query"] == ident and r["reference"] == row["reference"]]
        color = "#28756b" if unit == "nt" else "#894a73"
        field.hlines(y, 0, 100, color="#d9dfe4", linewidth=5)
        for interval in segments:
            begin = 100 * (int(interval["reference_begin"]) - 1) / length
            end = 100 * int(interval["reference_end"]) / length
            field.hlines(y, begin, end, color=color, linewidth=6)
        breadth = float(row["reference_breadth_pct"])
        field.text(102, y, f'{breadth:.2f}%   {row["reference"]} ({unit})', va="center", fontsize=8)
        labels.append(f'{row["sample"]} · {ident.split("_")[1]}')
    field.set(yticks=range(len(labels)), yticklabels=labels, ylim=(len(labels)-0.5,-0.5),
              xlim=(0,151), xticks=[0,25,50,75,100], xlabel="Position along each reference (%)")
    field.tick_params(axis="y", labelsize=8, length=0)
    field.set_title("(c) Environmental contigs aligned to nucleotide and protein references",loc="left",fontsize=11)
    field.spines[["right","top","left"]].set_visible(False)
    fig.subplots_adjust(left=.18,right=.99,hspace=.93,bottom=.075)
    save(fig,output,"Figure_3_Reference_comparisons")

if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data",type=Path,default=Path(__file__).resolve().parents[1]/"data")
    parser.add_argument("--output",type=Path,required=True)
    args=parser.parse_args()
    args.output.mkdir(exist_ok=True,parents=True)
    families(args.data,args.output)
    references(args.data,args.output)
