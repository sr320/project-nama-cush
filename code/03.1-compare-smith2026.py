#!/usr/bin/env python3
"""Literature check: SNV scan peaks (SaNama_1.0) against Smith et al. 2026 (Conserv Genet 27:43).

Smith et al. regions are read from their Supplementary Material 2 (ESM3, AllCandidates: one region
per position of strongest association and ecotype) and 100 kb PBS windows from ESM5. Their
coordinates are SaNama_1.0, chromosome Sna n = chr n. Writes one row per peak with the overlapping
Smith regions, genes at their POSA, and the maximum Z-transformed PBS per ecotype inside the peak.
A null count comes from moving each peak to a random position on its own chromosome (1,000 times).
The supplements are not in the repo: download ESM3 and ESM5 from doi:10.1007/s10592-026-01762-1.
Usage (from the repo root):
  03.1-compare-smith2026.py <supplement_dir> <out.tsv>
"""
import openpyxl, csv, random, statistics, sys, collections
S=sys.argv[1].rstrip('/')+'/'
peaks=list(csv.DictReader(open('analyses/02-snv-scan/snv_scan_peaks.SaNama_1.0.tsv'),delimiter='\t'))
# Smith regions from AllCandidates
wb=openpyxl.load_workbook(S+'10592_2026_1762_MOESM3_ESM.xlsx',read_only=True)
reg={}
for r in list(wb['AllCandidates'].iter_rows(values_only=True))[9:]:
  if not r[0] or r[2] is None: continue
  k=(r[1],int(r[2]),int(r[3]),int(r[4]),r[12])
  d=reg.setdefault(k,{'c2':r[6],'n':r[7],'genes':[]})
  if r[5] is not None and int(r[5])==0 and r[11]: d['genes'].append(r[11].replace('.',' '))
regs=[(k[1],k[2],k[3],k[4],k[0],v) for k,v in reg.items()]
print('Smith regions (POSA x ecotype):',len(regs), collections.Counter(r[3] for r in regs))
# PBS windows
wb=openpyxl.load_workbook(S+'10592_2026_1762_MOESM5_ESM.xlsx',read_only=True)
pbs=collections.defaultdict(list); chrlen={}
for r in wb['PBS'].iter_rows(min_row=2,values_only=True):
  if r[0] is None: continue
  c=int(r[0]); pbs[c].append((int(r[2]),int(r[3]),r[4],r[5],r[6])); chrlen[c]=max(chrlen.get(c,0),int(r[3]))
def ovl(c,s,e):
  return [x for x in regs if x[0]==c and x[1]<=e and x[2]>=s]
def maxpbs(c,s,e):
  w=[x for x in pbs[c] if x[0]<=e and x[1]>=s]
  if not w: return (None,None,None)
  return tuple(round(max(x[i] for x in w),2) for i in (2,3,4))
out=[]; hit=0
for p in peaks:
  c=int(p['chromosome'][3:]); s=int(p['start']); e=int(p['end'])
  o=ovl(c,s,e); h,si,l=maxpbs(c,s,e)
  if o: hit+=1
  out.append([p['peak'],p['chromosome'],s,e,p['near_fixed'],p['siscowet_allele'],p['lean_allele'],
    ';'.join(sorted({x[3] for x in o})), ';'.join(sorted({f'{x[0]}:{x[1]}-{x[2]}' for x in o})),
    ';'.join(sorted({x[4] for x in o})), ';'.join(sorted({g for x in o for g in x[5]['genes']}))[:200], l,si,h])
print('our peaks overlapping a Smith region:',hit,'of',len(peaks))
# null: shift each peak to random position on same chromosome, 1000 reps
random.seed(1); null=[]
for i in range(1000):
  n=0
  for p in peaks:
    c=int(p['chromosome'][3:]); L=int(p['end'])-int(p['start']); s=random.randint(0,chrlen[c]-L)
    n+=bool(ovl(c,s,s+L))
  null.append(n)
print('null mean',statistics.mean(null),'95th',sorted(null)[949],'max',max(null),'p(>=obs)',sum(x>=hit for x in null)/1000)
# PBS: genome-wide 99th pct of lean and siscowet Z
allL=sorted(x[4] for c in pbs for x in pbs[c]); allS=sorted(x[3] for c in pbs for x in pbs[c])
print('genome 99th pct Z_PBS lean',round(allL[int(.99*len(allL))],2),'siscowet',round(allS[int(.99*len(allS))],2))
print('peaks with max lean or siscowet Z>3:',sum(1 for r in out if r[11] is not None and (r[11]>3 or r[12]>3)))
hdr=['peak','chromosome','start','end','near_fixed','siscowet_allele','lean_allele','smith_ecotypes','smith_regions','smith_posa','smith_genes_at_posa','max_z_pbs_lean','max_z_pbs_siscowet','max_z_pbs_humper']
w=csv.writer(open(sys.argv[2],'w',newline=''),delimiter='\t',lineterminator='\n'); w.writerow(hdr); w.writerows(out)
