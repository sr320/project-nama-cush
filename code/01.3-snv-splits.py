import gzip, sys, itertools, collections
ALL = ["bc2041","bc2068","bc2069","bc2070","bc2071","bc2072","bc2073","bc2096"]
SPL = [g for g in itertools.combinations(range(8),4) if 0 in g]
tot = collections.Counter(); peak = collections.Counter()
for line in gzip.open(sys.argv[1],"rt"):
    if line.startswith("##"): continue
    f = line.rstrip().split("\t")
    if line[0]=="#":
        names=[n.split("/")[-1].split(".")[0] for n in f[9:]]; order=[names.index(a) for a in ALL]; continue
    if len(f[3])!=1 or len(f[4])!=1 or float(f[5])<30: continue
    i=f[8].split(":").index("AD"); ad=[]
    for g in f[9:]:
        a=g.split(":")[i].split(",")
        ad.append((int(a[0]),int(a[1])) if len(a)>=2 and "." not in a else (0,0))
    ad=[ad[k] for k in order]
    R=sum(a[0] for a in ad); A=sum(a[1] for a in ad)
    if A < 8 or R < 8: continue
    pos=int(f[1]); inpk = 65e6<=pos<71e6 or 76e6<=pos<77e6
    for g in SPL:
        r=sum(ad[k][0] for k in g); a=sum(ad[k][1] for k in g)
        n1=r+a; n2=R+A-n1
        if n1<8 or n2<8: continue
        if abs(a/n1-(A-a)/n2)>=0.9:
            tot[g]+=1
            if inpk: peak[g]+=1
print("group_a\tnear_fixed_chr1\tnear_fixed_65-71_76-77Mb\tis_ecotype_split")
for g in sorted(SPL,key=lambda g:-tot[g]):
    print(",".join(ALL[k] for k in g), tot[g], peak[g], int(g==(0,1,2,3)), sep="\t")
