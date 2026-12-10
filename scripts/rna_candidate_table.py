import csv, io
from zipfile import ZipFile
from pathlib import Path
from collections import defaultdict
import argparse
parser = argparse.ArgumentParser(description="Tabulate candidate lineages and separate taxonomic and read support.")
parser.add_argument("assignments", type=Path, help="Domain-specific vConTACT3 and geNomad assignment archive")
parser.add_argument("memberships", type=Path, help="Environmental catalog and library coverage archive")
parser.add_argument("output", type=Path)
args = parser.parse_args()
a = ZipFile(args.assignments)
m = ZipFile(args.memberships)
def get(z,n):
 with z.open(n) as f:
  return list(csv.DictReader(io.TextIOWrapper(f,encoding='utf-8-sig'),delimiter='\t' if n.endswith('.tsv') else ','))
rows=[];groups=['Bulk','Calliandra','Eremophila','Hesperaloe','PageSprings','Whipstone']
ranks=['realm','kingdom','phylum','class','order','family']
for g in groups:
 members=get(m,f'{g}/near_membership.tsv')
 gn={r['seq_name']:r for r in get(a,f'{g}/gn/catalog_virus_summary.tsv')}
 vcs={}
 for c in ('exact','near'):
  ids={r[c+'_representative'] for r in members}
  for domain in ('eukaryotes','prokaryotes'):
   vc={}
   for r in get(a,f'{g}/{c}/{domain}/final_assignments.csv'):
    names=ids.intersection([r['Genome'],r['GenomeName']])
    if not names:continue
    assert len(names)==1 and r['Reference'].lower()!='true'
    k=names.pop();assert k not in vc;vc[k]=r
   vcs[c,domain]=vc
 cover=defaultdict(list)
 for lib in m.namelist():
  if lib.startswith(g+'/') and lib.endswith('_coverage.tsv'):
   for x in get(m,lib):
    cover[x['exact_representative']].append((int(x['covered_nt'])/int(x['length_nt']),x['library']))
 idset={r['exact_representative'] for r in members}
 for n in sorted(idset):
  call=gn.get(n,{})
  lineage=call.get('taxonomy','')
  es=vcs['exact','eukaryotes'].get(n,{})
  ps=vcs['exact','prokaryotes'].get(n,{})
  near=vcs['near','eukaryotes'].get(n,{})
  def rib(r):return 'Riboviria' in r.get('realm_prediction','').split('|')
  if 'Riboviria' not in lineage.split(';') and not any(rib(vc.get(n,{})) for vc in vcs.values()):continue
  if rib(es):
   assert es['kingdom_prediction'].startswith('unplaced_') and es['phylum_prediction'].startswith('unplaced_') and es['class_prediction'].startswith('unplaced_') and es['order_prediction'].startswith('novel_') and es['family_prediction'].startswith('novel_')
  best=max(cover[n])
  rows.append((g,n,lineage,call.get('virus_score',''),es,ps,near,best))
table=args.output
supp=[]
for g,n,l,score,eu,pro,near,best in rows:
 gg={x['seq_name']:x for x in get(a,g+'/gn/catalog_virus_summary.tsv')}.get(n,{})
 lens={int(x['length_nt']) for x in get(m,g+'/exact_membership.tsv') if x['representative']==n}; assert len(lens)==1
 e=eu['realm_prediction']; fam=l.endswith(';Tombusviridae')
 if fam:
  sup={'Riboviria':'Family predicted by geNomad; realm concordant','Monodnaviria|Riboviria':'Family predicted by geNomad; vConTACT3 realm ambiguous','Monodnaviria':'Family predicted by geNomad; vConTACT3 realm discordant','singleton':'Family predicted by geNomad; vConTACT3 singleton'}[e]
 elif not l: sup='Realm only; geNomad unassigned' if e=='Riboviria' else 'Ambiguous realm; geNomad unassigned'
 else:sup='Conflicting classifiers; geNomad DNA-virus lineage'
 named=l.split(';')[1:] if fam else [(e if e=='Riboviria' else 'Ambiguous')]+['Unresolved']*5
 assert len(named)==6
 supp.append([n,g,lens.pop(),*named,sup,'Positive-sense RNA lineage; no obligatory DNA intermediate' if fam else 'Unresolved',l or 'No whole-contig call',score or 'NA',gg.get('n_hallmarks','NA'),e,pro['realm_prediction'],eu['family_evidence'] or 'NA',eu['family_network_support'] or 'NA',f'{best[0]*100:.2f}',best[1]])
with table.open('w') as f:
 w=csv.writer(f,delimiter='\t',lineterminator='\n')
 w.writerow(['Contig_ID','Soil_group','Length_nt','Candidate_realm','Candidate_kingdom','Candidate_phylum','Candidate_class','Candidate_order','Candidate_family','Taxonomic_support','Inferred_replication_strategy','geNomad_full_lineage','geNomad_virus_score','geNomad_hallmark_count','vConTACT3_eukaryotic_realm','vConTACT3_prokaryotic_realm','vConTACT3_eukaryotic_family_evidence','vConTACT3_eukaryotic_family_network_support','Maximum_single_library_breadth_pct','Library_at_maximum_breadth'])
 w.writerows(supp)
with table.open() as f:
 data=list(csv.DictReader(f,delimiter='\t'))
addcols=['Alternative_DNA_phylum','Alternative_DNA_class','Alternative_DNA_order','Alternative_DNA_family']
fields=list(data[0])
pos=fields.index('geNomad_full_lineage')
fields[pos:pos]=addcols
for r in data:
 lineage=r['geNomad_full_lineage'].split(';')
 alt=[(v or 'Unresolved') for v in lineage[3:7]] if 'Monodnaviria' in lineage else ['NA']*4
 r.update(zip(addcols,alt,strict=True))
with table.open('w') as f:
 w=csv.DictWriter(f,delimiter='\t',lineterminator='\n',fieldnames=fields);w.writeheader();w.writerows(data)
