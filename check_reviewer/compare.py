import os, glob, filecmp, re
OUT='/tmp/revgap/work/out'; CD='/root/w/gap13/cdir'; TD='/root/w/gap13/tdir'
Ds=[2,4,6,8,10,12,14,16,18,20,30,40,50,60,80,100]
nsame=0; ndiff=[]
for fn in sorted(glob.glob(OUT+'/*_[ct]0*.txt')):
    b=os.path.basename(fn); m=re.match(r'(.*)_([ct])(\d{6})\.txt',b); typ,k=m.group(2),m.group(3)
    orig=(CD if typ=='c' else TD)+'/%s%s.txt'%(typ,k)
    if filecmp.cmp(fn,orig,shallow=False): nsame+=1
    else: ndiff.append(b)
print('chunk files identical:',nsame,'different:',ndiff)
def rc(k):
    c={'H':{}, 'F':{}, 'R':{D:[] for D in Ds}}; S2=0
    for l in open(CD+'/c%06d.txt'%k):
        t=l.split()
        if t[0]=='K': c['cnt'],c['first'],c['last']=map(int,t[4:7])
        elif t[0]=='S': S2+=int(t[3])
        elif t[0]=='H': c['H'][int(t[1])]=int(t[2])
        elif t[0]=='F': c['F'][int(t[1])]=tuple(map(int,t[2:8]))
        elif t[0]=='R': c['R'][int(t[1])].append((int(t[2]),int(t[3])))
    c['S2']=S2
    T=open(TD+'/t%06d.txt'%k).read().split('\n')
    K=list(map(int,T[0].split()[5:])); c['f1'],c['f2'],c['l2'],c['l1']=K
    c['G'],c['E'],c['L'],c['mh'],c['mp']=map(int,T[1].split()[1:])
    return c
allok=True
for wf in sorted(glob.glob(OUT+'/*_win.txt')):
    L=open(wf).read().split('\n'); t=L[0].split()
    A,B=int(t[1]),int(t[2]); w=dict(cnt=int(t[4]),S2=int(t[6]),maxg=int(t[8]),G=int(t[12]),E=int(t[14]),L=int(t[16]),maxtie=int(t[18]),maxtiep=int(t[20]))
    wr={int(l.split()[1]):(int(l.split()[2]),int(l.split()[3])) for l in L[1:] if l.startswith('RUN')}
    kA,kB=A//10**9,B//10**9
    if kB>10000: print(os.path.basename(wf),'window natural stats skipped (needs chunk 10001)'); continue
    cs={k:rc(k) for k in range(kA-1,min(kB,10000)+1) if os.path.exists(CD+'/c%06d.txt'%k)}
    cnt=S2=0; maxg=0; G=E=Lc=0; mt=0; mtp=0
    for k in range(kA,kB):
        c=cs[k]; p=cs[k-1]
        cnt+=c['cnt']; g0=c['first']-p['last']; S2+=c['S2']+g0*g0; maxg=max(maxg,g0,max(c['H']))
        G+=c['G'];E+=c['E'];Lc+=c['L']
        if c['mh']>mt: mt,mtp=c['mh'],c['mp']
        n=cs[k+1]
        for (x,y,z) in [(c['l2'],c['l1'],n['f1']),(c['l1'],n['f1'],n['f2'])]:
            d1,d2=y-x,z-y
            if d2>d1: G+=1
            elif d2<d1: Lc+=1
            else:
                E+=1
                if d1>mt: mt,mtp=d1,x
    mine=dict(cnt=cnt,S2=S2,maxg=maxg,G=G,E=E,L=Lc,maxtie=mt,maxtiep=mtp)
    bad=[(key,w[key],mine[key]) for key in w if w[key]!=mine[key] and key!='maxtiep']
    # runs
    rbad=[]
    for D in Ds:
        best=(0,0); cur=0; curst=0
        for k in range(kA,kB):
            c=cs[k]; seen,pre,suf,sufst,bd,nrec=c['F'][D]
            joined = k>kA and c['first']-cs[k-1]['last']>D
            if not seen:
                if joined: cur+=c['cnt']
                else: cur,curst=c['cnt'],c['first']
                continue
            cands=[((cur+pre) if joined else pre, curst if joined else c['first'])]
            if not joined and cur>0: cands.insert(0,(cur,curst))
            cands+= [(L_,s0) for (s0,L_) in c['R'][D]]
            for (L_,s0) in cands:
                if L_>best[0]: best=(L_,s0)
            cur,curst=suf,sufst
        if cur>best[0]: best=(cur,curst)
        if best!=wr[D]: rbad.append((D,wr[D],best))
    ok=not bad and not rbad
    allok&=ok
    print(os.path.basename(wf), A, B, 'OK' if ok else 'MISMATCH', bad, rbad, 'maxtie',w['maxtie'],w['maxtiep'],mtp, 'maxgap',w['maxg'])
print('ALL WINDOWS OK' if allok else 'SOME MISMATCH')
