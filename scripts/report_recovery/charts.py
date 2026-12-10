"""Reproducible rendering from v4 assignments and verified edges."""
import math
from collections import Counter
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.colors import to_hex
from matplotlib.lines import Line2D

SPECIAL=('Unresolved family','No assigned realm','Multiple family labels',
         'Conflicting assignments','Multiple realm labels')
SEED=71329


def components(graph):
    visited=set()
    parts=[]
    for start in sorted(graph):
        if start in visited:
            continue
        stack=[start]
        visited.add(start)
        part=[]
        while stack:
            node=stack.pop()
            part.append(node)
            for target in graph[node]:
                if target not in visited:
                    visited.add(target)
                    stack.append(target)
        parts.append(sorted(part))
    return sorted(parts,key=lambda part:(-len(part),part[0]))


def spring_component(nodes, graph):
    """Fruchterman–Reingold with blocked repulsion and unweighted edges."""
    n=len(nodes)
    if n==2:
        return np.array([[-0.5,0.0],[0.5,0.0]])
    index={node:i for i,node in enumerate(nodes)}
    pairs=sorted((index[a],index[b]) for a in nodes for b in graph[a] if a<b)
    source,target=np.asarray(pairs).T
    xy=np.random.default_rng(SEED).uniform(-0.5,0.5,(n,2))
    k=1/math.sqrt(n)
    for temp in np.linspace(.09,.001,55):
        force=np.zeros_like(xy)
        # Only a block of the pairwise displacement matrix is needed at a time.
        for first in range(0,n,96):
            block=slice(first,first+96)
            delta=xy[block,None,:]-xy[None,:,:]
            norm2=np.maximum(np.einsum('ijk,ijk->ij',delta,delta),1.e-8)
            force[block]=np.einsum('ij,ijk->ik',(k*k)/norm2,delta)
        delta=xy[source]-xy[target]
        attraction=delta*(np.linalg.norm(delta,axis=1)/k)[:,None]
        for dim in (0,1):
            force[:,dim]+=np.bincount(target,weights=attraction[:,dim],minlength=n)
            force[:,dim]-=np.bincount(source,weights=attraction[:,dim],minlength=n)
        xy+=force*(temp/np.maximum(np.linalg.norm(force,axis=1),1.e-8))[:,None]
    xy-=(xy.max(axis=0)+xy.min(axis=0))/2
    return xy/max(float(np.ptp(xy,axis=0).max()),1.e-8)


def positions(nodes, edges):
    graph={}
    for a,b in edges:
        graph.setdefault(a,set()).add(b)
        graph.setdefault(b,set()).add(a)
    parts=components(graph)
    spans=[math.sqrt(len(part))+1.5 for part in parts]
    limit=1.25*math.sqrt(sum(s*s for s in spans))
    linked={}
    x=y=row_height=0.0
    for part,span in zip(parts,spans):
        if x and x+span>limit:
            x=0
            y+=row_height
            row_height=0
        points=spring_component(part,graph)*(span-1.5)+[x+span/2,y+span/2]
        linked.update(zip(part,points))
        row_height=max(row_height,span)
        x+=span
    isolates=sorted(set(nodes)-linked.keys())
    columns=max(1,math.ceil(math.sqrt(4*len(isolates))))
    unlinked={n:(i%columns,-(i//columns)) for i,n in enumerate(isolates)}
    return linked,unlinked


def network(self,assignment,edges,name,title):
    linked,isolates=positions(assignment,edges)
    fig,(top,bottom)=plt.subplots(2,1,figsize=(9,8.6),gridspec_kw={'height_ratios':[3,1]})
    fig.suptitle(title,weight='bold',y=.98)
    ordered=sorted(edges)
    if ordered:
        lines=[(linked[a],linked[b]) for a,b in ordered]
        dense=len(lines)>10000
        top.add_collection(LineCollection(lines,linewidths=.22 if dense else .55,
                                         colors='#56616A',alpha=.10 if dense else .5))
    for ax,points,panel in [(top,linked,'Connected representatives'),(bottom,isolates,'Isolated representatives')]:
        ax.axis('off')
        ax.set_aspect('equal')
        subtitle=f'{panel} ({len(points):,})'
        if ax is top:
            subtitle+=f'   |   {len(edges):,} verified edges'
        ax.set_title(subtitle,loc='left',fontsize=10)
        for family in sorted({assignment[n] for n in points}):
            arr=np.asarray([v for n,v in points.items() if assignment[n]==family])
            size=max(2,min(28,3500/max(1,len(points))))
            markers=ax.scatter(arr[:,0],arr[:,1],s=size,c=self.colors[family],
                               linewidths=.18,edgecolors='#454545',zorder=2)
            self.check(name,family,markers.get_facecolors()[0])
        ax.autoscale_view()
        ax.margins(.035)
    fig.subplots_adjust(hspace=.19)
    self.save(fig,name)
    return linked,isolates

class Charts:
    def __init__(self,dest,colors):
        self.dest=dest;self.colors=colors;self.audit=[]
        dest.mkdir(parents=True,exist_ok=True)
        matplotlib.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'pdf.fonttype':42})
    def check(self,image,fam,actual):
        actual=to_hex(actual).upper()
        if actual!=self.colors[fam]:raise ValueError(f'Color drift for {fam} in {image}')
        self.audit.append((image,'family',fam,actual))
    def save(self,fig,name):
        for ext in ('pdf','png'):
            fig.savefig(self.dest/(name+'.'+ext),dpi=360,bbox_inches='tight',facecolor='white')
        plt.close(fig)
    def legend(self,keys):
        keys=sorted(keys-set(SPECIAL))+[k for k in SPECIAL if k in keys]
        for n,start in enumerate(range(0,len(keys),45),1):
            chunk=keys[start:start+45];cols=min(3,math.ceil(len(chunk)/15));rows=math.ceil(len(chunk)/cols)
            fig,ax=plt.subplots(figsize=(max(4,3.1*cols),.32*rows+1))
            ax.axis('off');name='family_legend_'+str(n)
            handles=[]
            for k in chunk:
                h=Line2D([],[],ls='none',marker='o',mfc=self.colors[k],mec='#444444',mew=.4,ms=8,label=k)
                self.check(name,k,h.get_markerfacecolor());handles.append(h)
            ax.legend(handles=handles,ncol=cols,loc='center',frameon=False)
            ax.set_title('Taxonomic family',loc='left',weight='bold')
            self.save(fig,name)
    def bars(self,datasets,name,title,xlabel):
        keys=sorted(set().union(*(set(v) for v in datasets.values()))-set(SPECIAL))+[k for k in SPECIAL if any(k in v for v in datasets.values())]
        fig,ax=plt.subplots(figsize=(8,max(2.9,.33*len(datasets)+1.4)))
        y=np.arange(len(datasets));left=np.zeros(len(y)); ax.set_yticks(y,labels=[n.replace('PageSprings','Page Springs') for n in datasets])
        for k in keys:
            a=np.array([d[k] for d in datasets.values()])
            bars=ax.barh(y,a,left=left,color=self.colors[k],height=.72)
            self.check(name,k,bars[0].get_facecolor());left+=a
        ax.invert_yaxis();ax.set_xlabel(xlabel);ax.set_title(title,loc='left',weight='bold')
        ax.spines[['top','right']].set_visible(False)
        self.save(fig,name)
    network = network
    def panel_bars(self,rows,molecule,page):
        import re
        names=[r['family'].strip().capitalize() if re.fullmatch(r'[A-Za-z][A-Za-z0-9-]*idae',r['family'].strip(),re.I) else SPECIAL[0] for r in rows]
        fig,(a,b)=plt.subplots(1,2,figsize=(8,max(3,len(rows)*.27+1.1)),sharey=True)
        name=f'panel_{molecule}_{page}'
        y=np.arange(len(rows))
        for ax,field,title in [(a,'database_count','Design references'),(b,'capture_probe_count','Capture probes')]:
            patches=ax.barh(y,[int(r[field]) for r in rows],color=[self.colors[k] for k in names])
            for k,patch in zip(names,patches):self.check(name,k,patch.get_facecolor())
            ax.set_xlabel('Count');ax.set_title(title,loc='left');ax.spines[['top','right']].set_visible(False)
        a.set_yticks(y,labels=[r['family'] for r in rows]);a.invert_yaxis()
        fig.suptitle(f'{molecule} panel composition · {page}',fontweight='bold');fig.tight_layout()
        self.save(fig,name)
