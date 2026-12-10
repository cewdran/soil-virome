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
    fig, (ax, locus, field) = plt.subplots(3,1,figsize=(7.6,7.2),gridspec_kw={"height_ratios":[2,1.05,1.05]})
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
    field.axis("off")
    field.set_title("(c) Matches identified in the environmental SPAdes assemblies",loc="left",fontsize=11)
    table_rows=[[r["sample"],r["query_length_nt"],r["match_type"],r["reference"],f'{int(r["reference_length"]):,} {r["reference_unit"]}'] for r in records if r["sample"]!="Post-enrichment control"]
    t=field.table(cellText=table_rows,colLabels=["Soil group","Query (nt)","Search","Reference","Ref. length"],cellLoc="left",colLoc="left",bbox=[0,.10,1,.82])
    t.auto_set_font_size(False);t.set_fontsize(8)
    for (r,c),cell in t.get_celld().items():
        cell.set_linewidth(.3);cell.set_edgecolor("#c2cbd0")
        if r==0:cell.set_facecolor("#e2eaf0");cell.get_text().set_weight("bold")
    fig.subplots_adjust(left=.17,right=.98,hspace=1.0,bottom=.05)
    save(fig,output,"Figure_3_Reference_comparisons")

if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data",type=Path,default=Path(__file__).resolve().parents[1]/"data")
    parser.add_argument("--output",type=Path,required=True)
    args=parser.parse_args()
    args.output.mkdir(exist_ok=True,parents=True)
    families(args.data,args.output)
    references(args.data,args.output)
