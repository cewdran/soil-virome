"""Finish the report from the verified, partially rendered return of Puma job 25026436."""
import argparse
import csv
import hashlib
import io
import json
import os
import re
import shutil
import sys
import tempfile
from collections import Counter, defaultdict
from pathlib import Path
from zipfile import ZipFile, ZIP_DEFLATED
from charts import Charts, SEED, SPECIAL, matplotlib, np

EXPECTED='2237b933859355ddc166b295b0dd9a34ab22e52d3a52ca13aeaa10fed748ddc8'
KIT=Path(__file__).resolve().parent


def sha(path):
    h=hashlib.sha256()
    with path.open('rb') as stream:
        for chunk in iter(lambda:stream.read(1<<20),b''):
            h.update(chunk)
    return h.hexdigest()


def rows(z,name,sep='\t'):
    with z.open(name) as raw, io.TextIOWrapper(raw,encoding='utf-8-sig',newline='') as stream:
        yield from csv.DictReader(stream,delimiter=sep)


def table(path,cols,data):
    with path.open('w',encoding='utf-8',newline='') as f:
        w=csv.writer(f,delimiter='\t',lineterminator='\n')
        w.writerow(cols.split())
        w.writerows(data)


def require(ok,msg):
    if not ok:
        raise ValueError(msg)


def render(z,out):
    manifests=list(rows(z,'provenance/inputs.tsv'))
    groups=[r['group'] for r in manifests]
    catalogs=('exact','near')
    keys=[(g,c) for g in groups for c in catalogs]
    size={(r['group'],c):int(r[c]) for r in manifests for c in catalogs}
    require(len(set(keys))==12,'Expected six groups and two catalogs')
    colors={r['taxon']:r['hex_sRGB'] for r in rows(z,'taxon_colors.tsv')}
    plots=Charts(out/'figures',colors)
    full={key:{} for key in keys}
    selected={key:{} for key in keys}
    for r in rows(z,'assignments.tsv'):
        key=r['group'],r['catalog']
        n=r['contig'];family=r['display_family']
        require(n not in full[key] and family in colors,'Duplicate ID or missing color: '+n)
        full[key][n]=family
        if any(re.fullmatch(r'[A-Za-z][A-Za-z0-9-]*viria',r[field].strip(),re.I)
               for field in ('prok_realm','euk_realm')):
            selected[key][n]=family
    counts={k:Counter(v.values()) for k,v in full.items()}
    orig_counts=defaultdict(Counter)
    for r in rows(z,'group_counts.tsv'):
        orig_counts[r['group'],r['catalog']][r['family']]=int(r['representatives'])
    require(counts==orig_counts and all(len(full[k])==size[k] for k in keys),'Group counts disagree')
    verified={k:{} for k in keys}
    for r in rows(z,'edges.tsv'):
        k=r['group'],r['catalog'];a,b=r['source'],r['target']
        require(a<b and a in selected[k] and b in selected[k] and (a,b) not in verified[k],'Invalid edge '+str((k,a,b)))
        flags={d for d in ('prokaryotes','eukaryotes') if r[d]=='True'}
        require(bool(flags),'No domain support for verified edge')
        verified[k][a,b]=flags
    observed=defaultdict(set);audit_counts=Counter()
    # The actual source has explicit verdicts for all native domain edges.
    # An undecided row must never silently become a verified edge.
    for r in rows(z,'native_edge_audit.tsv'):
        key=r['group'],r['catalog']
        verdict=r['threshold_status']
        require(verdict in ('verified','below'),'Unexpected unresolved edge in archived input')
        audit_counts[key,verdict]+=1
        if verdict=='verified':
            observed[key,r['source'],r['target']].add(r['domain'])
    require(all(n>0 for n in [sum(audit_counts[k,v] for v in ('verified','below')) for k in keys]),'Incomplete native edge audit')
    require(len(observed)==sum(map(len,verified.values())),'Verified edge count disagrees')
    for k in keys:
        require(all(observed[k,a,b]==d for (a,b),d in verified[k].items()),'Domain support disagrees: '+str(k))
    gn={g:Counter() for g in groups};labels=set()
    seen=set()
    for r in rows(z,'genomad_whole_contig_calls.tsv'):
        g=r['group'];n=r['contig'];f=r['family']
        require(n in full[g,'exact'] and (g,n) not in seen,'Unexpected geNomad ID')
        seen.add((g,n));labels.add(f)
        if f not in SPECIAL:gn[g][f]+=1
    check=Counter(r['group'] for r in rows(z,'checkv.tsv'))
    require(check=={r['group']:int(r['evaluated']) for r in rows(z,'checkv_eligible_counts.tsv')},'Missing CheckV data')
    libs=defaultdict(Counter)
    for r in rows(z,'library_counts.tsv'):
        libs[r['library']][r['family']]=int(r['representatives_ge75pct'])
    require(len(libs)==20,'Expected 20 libraries')
    coords=[];summary=[]
    for k in keys:
        g,c=k
        print('Rendering',g,c,len(selected[k]),'nodes and',len(verified[k]),'edges',flush=True)
        labels.update(counts[k])
        linked,isolates=plots.network(selected[k],verified[k],f'{g}_{c}_network',
                    g.replace('PageSprings','Page Springs')+' · '+c+' · ≥3 shared genes supported')
        require(set(linked).isdisjoint(isolates) and set(linked)|set(isolates)==set(selected[k]),'Incomplete layout')
        for panel,data in [('connected',linked),('isolates',isolates)]:
            for n,xy in sorted(data.items()):
                require(np.isfinite(xy).all(),'Nonfinite coordinate')
                f=selected[k][n];coords.append((*k,n,*xy,f,colors[f],SEED,panel))
        summary.append((*k,'verified',len(full[k]),len(selected[k]),len(verified[k]),len(isolates),
                        sum(v for f,v in counts[k].items() if f not in SPECIAL),counts[k]['Conflicting assignments']))
    table(out/'network_summary.tsv','group catalog displayed_edge_set representatives realm_qualified_nodes edges isolates named_family_nodes conflicting_nodes',summary)
    table(out/'layout.tsv','group catalog contig x y family hex_sRGB seed panel',coords)
    table(out/'additional_verified_layout.tsv','group catalog contig x y family hex_sRGB seed panel',[])
    table(out/'network_read_errors.tsv','input error',[])
    panel_rows=list(rows(z,'provenance/panel_s3.csv',','))
    for molecule in ('DNA','RNA'):
        subset=[r for r in panel_rows if r['genome_type']==molecule and r['family']!='TOTAL']
        for page,i in enumerate(range(0,len(subset),22),1):
            plots.panel_bars(subset[i:i+22],molecule,page)
    for c in catalogs:
        plots.bars({g:counts[g,c] for g in groups},'group_'+c,'Environmental assemblies · '+c+' representatives','Number of contig representatives')
    named={g:Counter({f:n for f,n in counts[g,'exact'].items() if f not in SPECIAL}) for g in groups}
    for m,display,data in [('vcontact','vConTACT3',named),('genomad','geNomad',gn)]:
        name='named_viral_families_'+m
        table(out/(name+'.tsv'),'group family exact_representatives',[(g,f,n) for g in groups for f,n in sorted(data[g].items())])
        plots.bars(data,name,display+' · named viral families','Exact representatives assigned to a named viral family')
    plots.bars(libs,'libraries_exact','Read-supported representatives by library','Exact representatives with ≥75% breadth in the library')
    plots.legend(labels)
    table(out/'figure_color_audit.tsv','figure rank taxon hex_sRGB',plots.audit)
    figs=out/'figures'
    pdfs={p.stem for p in figs.glob('*.pdf')}
    require(len(pdfs)==23 and pdfs=={p.stem for p in figs.glob('*.png')} and pdfs=={r[0] for r in plots.audit},'Incomplete figure pair or missing color audit')
    require(all(colors[r[2]]==r[3] for r in plots.audit),'Figure color drift')
    return {'status':'COMPLETE','source_puma_collector':'25026436','source_puma_status':'PARTIAL',
            'source_archive_sha256':EXPECTED,'recovery':'Rendered from exported Puma data',
            'classification_complete':True,'groups_with_both_domains':12,'expected_group_catalogs':12,
            'unavailable':[],'network_threshold_unresolved':[],'figures_pdf_png_pairs':len(pdfs),
            'checkv_evaluated':sum(check.values()),'geNomad_named_family_exact':sum(sum(c.values()) for c in gn.values()),
            'native_edge_audit_domain_rows':sum(audit_counts.values()),'layout_engine':'Component-wise Fruchterman–Reingold with NumPy; isolates on a separate grid',
            'layout_seed':SEED,'python':sys.version.split()[0],'matplotlib':matplotlib.__version__,'numpy':np.__version__}


def finish(source,output):
    require(sha(source)==EXPECTED,'Expected the verified partial return from collector 25026436')
    if output.exists():
        sidecar=output.with_suffix('.zip.sha256.txt')
        if sidecar.is_file() and sidecar.read_text().split()[0]==sha(output):
            with ZipFile(output) as previous:
                state=json.loads(previous.read('run_status.json'))
            if state.get('status')=='COMPLETE' and state.get('source_archive_sha256')==EXPECTED:
                print('Verified existing completed report:',output);return
        raise FileExistsError('Choose another output path: '+str(output))
    with tempfile.TemporaryDirectory(dir=output.parent) as tmp, ZipFile(source) as z:
        root=Path(tmp);work=root/'generated';work.mkdir()
        require(z.testzip() is None,'Input ZIP CRC error')
        status=render(z,work)
        (work/'run_status.json').write_text(json.dumps(status,indent=2)+'\n')
        (work/'STATUS.txt').write_text('COMPLETE\n')
        shutil.copyfile(KIT/'README.md',work/'README.md')
        dest=root/'final.zip'
        with ZipFile(dest,'w',ZIP_DEFLATED,compresslevel=6) as target:
            for member in z.namelist():
                if member.startswith('figures/'):continue
                name=member if member.endswith('.tsv') and '/' not in member else 'source_v4/'+member
                with z.open(member) as src,target.open(name,'w') as dst:
                    shutil.copyfileobj(src,dst,length=1<<20)
            for f in sorted(work.rglob('*')):
                if f.is_file():target.write(f,f.relative_to(work))
            for f in ('README.md','charts.py','recover.py','RUN_ON_PUMA.sh'):
                target.write(KIT/f,'reproduce/'+f)
        with ZipFile(dest) as final:
            require(final.testzip() is None,'Output ZIP CRC error')
            for n in z.namelist():
                if '/' not in n and n.endswith('.tsv'):
                    old,new=z.getinfo(n),final.getinfo(n)
                    require((old.CRC,old.file_size)==(new.CRC,new.file_size),'Changed source table: '+n)
        digest=sha(dest)
        # Publish a fully checked archive without overwriting another run.
        os.link(dest,output)
        checksum=root/'checksum.txt'
        checksum.write_text(digest+'  '+output.name+'\n')
        os.replace(checksum,output.with_suffix('.zip.sha256.txt'))
        print('COMPLETE:',output,flush=True)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('source',type=Path);parser.add_argument('output',type=Path)
    args=parser.parse_args()
    finish(args.source.resolve(),args.output.resolve())
