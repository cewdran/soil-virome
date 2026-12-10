"""Summarize the returned alignments without copying sequence strings into publication files."""
from pathlib import Path
from collections import defaultdict
from itertools import groupby
import csv,shutil
import argparse
parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument('alignments',type=Path,help='Headerless BLAST table with the ten columns specified in the README')
parser.add_argument('--benchmark',type=Path,required=True,help='Table S4 for validation')
parser.add_argument('--output',type=Path,required=True)
args=parser.parse_args()
supp=args.output
supp.mkdir(parents=True,exist_ok=True)
def write(name,fields,rows):
 with (supp/name).open('w') as f:
  wr=csv.writer(f,delimiter='\t',lineterminator='\n');wr.writerow(fields.split());wr.writerows(rows)

groups=defaultdict(set);hsps=[]
with args.alignments.open() as stream:
 for row in csv.reader(stream,delimiter='\t'):
  q,s,ident,l,qs,qe,ss,se,qalign,salign=row
  if s != "NC_004607.1":raise ValueError("Unexpected control reference: "+s)
  ident=float(ident);l,qs,qe,ss,se=map(int,[l,qs,qe,ss,se]);assert len(qalign)==len(salign)==l
  ref=ss;step=1 if ss<=se else -1;covered=set()
  for a,b in zip(qalign,salign):
   if b!='-':
    if a!='-':covered.add(ref)
    ref+=step
  assert ref==se+step
  hsps.append((q,q.split('__')[0],ident,l,qs,qe,ss,se,len(covered),s))
  for thresh in (80,90,95,99,100):
   if ident>=thresh and l>=50:groups[q,thresh].update(covered)
write('Table_S12b_Control_alignments.tsv','query assembler identity_pct alignment_columns query_start query_end reference_start reference_end paired_reference_positions reference',hsps)
rows=[]
for (q,cut),pts in sorted(groups.items()):
 for _,grp in groupby(enumerate(sorted(pts)),lambda x:x[1]-x[0]):
  v=[x[1] for x in grp];rows.append((q,q.split('__')[0],cut,v[0],v[-1],2751))
write('Table_S12c_Control_intervals.tsv','query assembler min_identity_pct reference_begin reference_end reference_length_nt',rows)
names={'PenguiN':'penguin','MEGAHIT':'megahit','metaSPAdes':'metaspades','metaviralSPAdes':'metaviralspades'}
with args.benchmark.open() as f:
 for row in csv.DictReader(f,delimiter='\t'):
  for t in (80,90,95,99,100):
   union=set().union(*(v for (q,cut),v in groups.items() if cut==t and q.startswith(names[row['assembler']]+'__')))
   assert len(union)==int(row[f'covered_reference_positions_at_{t}pct_identity']),(len(union),row['assembler'],t)
for cut in (90,95):
 seqs=sorted([(len(v),q) for (q,t),v in groups.items() if t==cut and q.startswith('penguin')],reverse=True);print(cut,seqs[:2])
