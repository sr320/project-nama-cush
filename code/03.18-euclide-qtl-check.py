#!/usr/bin/env python3
"""Why the chr38 fat QTL of Euclide et al. 2022 does not reappear within families.

  03.18-euclide-qtl-check.py LG38 > analyses/03-cross-traits/euclide_qtl_check.txt

Run from the repository root. Uses the authors' own genotypes (Dryad Data S5,
coordinates of their draft assembly), F1 fish in families of more than five as
in the paper, and the traits of 03.16 without the sex adjustment. Each SNP is
tested for fat, length and weight three ways: all fish pooled, within cross
type, and within sire x dam family. Then lists the SNPs with pooled |t| > 8 on
LG38, LG1 and LG4 with their allele frequency in each cross type.
"""
import csv, gzip, collections, sys
import numpy as np
D='metadata/euclide2022/'
meta={r['SampleID']:r for r in csv.DictReader(open(D+'DataS4_master_metadata_10-19-21.csv'))}
raw=collections.defaultdict(lambda: collections.defaultdict(list))
for r in csv.DictReader(open(D+'DataS3_biodat.csv')):
    y=int(r['year'])
    try: raw['fat'][y].append((r['SampleID'],float(r['fatmeter'])))
    except ValueError: pass
    try: raw['length'][y].append((r['SampleID'],np.log(float(r['length_mm'])))); raw['weight'][y].append((r['SampleID'],np.log(float(r['weight_g']))))
    except ValueError: pass
tr={}
for t,yrs in (('fat',range(2015,2020)),('length',range(2014,2020)),('weight',range(2014,2020))):
    z=collections.defaultdict(list)
    for y in yrs:
        v=collections.defaultdict(list)
        for f,x in raw[t][y]: v[f].append(x)
        v={f:np.mean(x) for f,x in v.items()}
        if len(v)<30: continue
        m,s=np.mean(list(v.values())),np.std(list(v.values()))
        for f in v: z[f].append((v[f]-m)/s)
    tr[t]={f:np.mean(x) for f,x in z.items()}
f=gzip.open(D+'DataS5_LT_90_parsed_genotype_calls.txt.gz','rt')
h=f.readline().rstrip('\n').split('\t'); ids=h[7:]
keep=[i for i,s in enumerate(ids) if s in meta and meta[s]['type']=='F1' and s in tr['fat'] and meta[s]['sire_colony'] not in ('','NA') and meta[s]['dam_colony'] not in ('','NA')]
fam=[(meta[ids[i]]['sire_colony'],meta[ids[i]]['dam_colony']) for i in keep]
cnt=collections.Counter(fam)
keep=[i for i,k in zip(keep,fam) if cnt[k]>5]; fam=[k for k in fam if cnt[k]>5]
crs=[meta[ids[i]]['cross'] for i in keep]
print('fish',len(keep),'families',len(set(fam)),collections.Counter(crs))
info=[];G=[]
for l in f:
    p=l.rstrip('\n').split('\t')
    info.append((p[0],int(p[1]),p[2])); G.append([int(p[7+i]) if p[7+i] in '012' and p[7+i] else 9 for i in keep])
G=np.array(G,float); M=G<9
def grp(lab):
    u={k:j for j,k in enumerate(sorted(set(lab)))}; return np.array([u[k] for k in lab])
groups={'pooled':np.zeros(len(keep),int),'cross':grp(crs),'family':grp(fam)}
def within(y,g):
    F=np.zeros((len(g),g.max()+1)); F[np.arange(len(g)),g]=1
    ok=M&~np.isnan(y)[None,:]; okf=ok.astype(float); yy=np.nan_to_num(y)
    n=okf@F; n1=np.maximum(n,1); g0=np.where(ok,G,0)
    gd=np.where(ok,g0-((g0@F)/n1)@F.T,0); yd=np.where(ok,yy[None,:]-(((okf*yy)@F)/n1)@F.T,0)
    sgg,sgy,syy=(gd*gd).sum(1),(gd*yd).sum(1),(yd*yd).sum(1); df=ok.sum(1)-(n>0).sum(1)-1
    with np.errstate(all='ignore'):
        r2=np.clip(sgy**2/(sgg*syy),0,.999999); t=np.sign(sgy)*np.sqrt(r2*df/(1-r2))
    t[(sgg<10)|(df<10)]=np.nan; return t
chrom=np.array([c for c,_,_ in info]); pos=np.array([p for _,p,_ in info])
lgs=sorted(set(chrom)); print('LG names sample',lgs[:5],len(lgs))
c38=sys.argv[1]
for t in ('fat','length','weight'):
    y=np.array([tr[t].get(ids[i],np.nan) for i in keep])
    for name,g in groups.items():
        tt=within(y,g); a=np.abs(tt); ok=~np.isnan(a)
        infl=np.nanmedian(tt**2)/0.455
        order=np.argsort(-np.nan_to_num(a)); rank={i:r+1 for r,i in enumerate(order)}
        in38=np.where((chrom==c38)&ok)[0]
        best=in38[np.argmax(a[in38])]
        top=[f"{chrom[i]}:{pos[i]/1e6:.1f}({tt[i]:.1f})" for i in order[:6]]
        print(f"{t:7s}{name:7s} n_snp {ok.sum()} inflation {infl:.2f} max|t| {np.nanmax(a):.1f}  chr38 best {pos[best]/1e6:.2f}Mb t={tt[best]:.2f} rank {rank[best]}  top: {' '.join(top)}")
print()
y=np.array([tr['fat'].get(ids[i],np.nan) for i in keep]); crs=np.array(crs)
for c,lo,hi in (('LG38',0,30e6),('LG1',11e6,13e6),('LG4',9e6,9.6e6)):
    tp=within(y,groups['pooled']); tf=within(y,groups['family']); tc=within(y,groups['cross'])
    idx=np.where((chrom==c)&(pos>=lo)&(pos<=hi)&(np.abs(np.nan_to_num(tp))>8))[0]
    for i in idx:
        fr=' '.join(f"{k}={G[i][(crs==k)&M[i]].mean()/2:.2f}" for k in ('LxL','LxS','SxL','SxS'))
        print(c,pos[i],info[i][2],f"pooled t={tp[i]:.1f} cross t={tc[i]:.1f} family t={tf[i]:.1f}  alt freq {fr}")
