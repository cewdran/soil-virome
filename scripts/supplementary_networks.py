"""Draw the six exact and six near-identity networks from the measured edges and archived layout."""
import argparse
import csv
from collections import defaultdict
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection

def rows(path):
    with path.open(newline="") as stream:
        yield from csv.DictReader(stream,delimiter="\t")

def render(data, output):
    points=defaultdict(dict)
    edges=defaultdict(list)
    for row in rows(data/"layout.tsv"):
        points[row["group"],row["catalog"]][row["contig"]]=(float(row["x"]),float(row["y"]),row["panel"],row["hex_sRGB"])
    for row in rows(data/"edges.tsv"):
        key=row["group"],row["catalog"]
        nodes=points[key]
        edges[key].append((nodes[row["source"]][:2],nodes[row["target"]][:2]))
    for row in rows(data/"network_summary.tsv"):
        key=row["group"],row["catalog"]
        nodes=points[key]
        lines=edges[key]
        if len(lines)!=int(row["edges"]) or len(nodes)!=int(row["realm_qualified_nodes"]):
            raise ValueError(f"Inconsistent counts for {key}")
        fig,axes=plt.subplots(2,1,figsize=(9,8.6),gridspec_kw={"height_ratios":[3,1]})
        fig.suptitle(f'{key[0].replace("PageSprings","Page Springs")} · {key[1]}', weight="bold")
        dense=len(lines)>10000
        axes[0].add_collection(LineCollection(lines,linewidths=.22 if dense else .55,colors="#56616A",alpha=.1 if dense else .5))
        for ax,panel in zip(axes,("connected","isolates")):
            coords=[v for v in nodes.values() if v[2]==panel]
            size=max(2,min(28,3500/max(1,len(coords))))
            ax.scatter([v[0] for v in coords],[v[1] for v in coords],s=size,c=[v[3] for v in coords],edgecolors="#454545",linewidths=.18)
            ax.set_aspect("equal");ax.axis("off");ax.margins(.035)
            label=f"Connected representatives ({len(coords):,}), {len(lines):,} edges" if panel=="connected" else f"Isolated representatives ({len(coords):,})"
            ax.set_title(label,loc="left",fontsize=10)
        for ext in ("pdf","png"):
            fig.savefig(output/f"{key[0]}_{key[1]}_network.{ext}",bbox_inches="tight",dpi=300)
        plt.close(fig)

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--data",type=Path,default=Path(__file__).resolve().parents[1]/"data")
    p.add_argument("--output",type=Path,required=True)
    args=p.parse_args();args.output.mkdir(exist_ok=True,parents=True)
    render(args.data,args.output)
