import os
cd='/root/w/gap13/cdir'; td='/root/w/gap13/tdir'
Ds=[2,4,6,8,10,12,14,16,18,20,30,40,50,60,80,100]
prevlast=None; tot=0; bad=[]
Ctot=0; maxg=0; tail={600:0,500:0,400:0}
for k in range(10001):
    L=open(f'{cd}/c{k:06d}.txt').read().split('\n')
    assert L[-2]=='E' or 'E' in L, k
    K=L[0].split(); assert int(K[1])==k and int(K[2])==k*10**9 and int(K[3])==(k+1)*10**9, k
    cnt,first,last=map(int,K[4:7])
    S=[l.split() for l in L if l.startswith('S ')]; H=[l.split() for l in L if l.startswith('H ')]
    F=[l.split() for l in L if l.startswith('F ')]; R=[l.split() for l in L if l.startswith('R ')]
    assert len(S)==100
    sc=sum(int(s[2]) for s in S); s2=sum(int(s[3]) for s in S)
    hc=sum(int(h[2]) for h in H); h2=sum(int(h[1])**2*int(h[2]) for h in H)
    if sc!=cnt or hc!=cnt-1 or s2!=h2: bad.append(('cS',k,sc,cnt,hc,s2,h2))
    if not(k*10**9<=first<=last<(k+1)*10**9): bad.append(('range',k))
    # per F: check bad count consistency: bad + (#gaps > D) = cnt-1
    for f in F:
        D=int(f[1]); seen=int(f[2]); pre,suf,sufst,b,nrec=map(int,f[3:8])
        big=sum(int(h[2]) for h in H if int(h[1])>D)
        if b+big!=cnt-1: bad.append(('Fbad',k,D))
        if nrec!=sum(1 for r in R if int(r[1])==D): bad.append(('nrec',k,D))
        if not seen and suf!=cnt: bad.append(('suf',k,D))
    T=open(f'{td}/t{k:06d}.txt').read().split('\n')
    TK=list(map(int,T[0].split()[1:]))
    assert TK[0]==k and TK[1]==k*10**9
    tcnt,f1,f2,l2,l1=TK[3:8]
    if tcnt!=cnt or f1!=first or l1!=last: bad.append(('tK',k))
    g,e,l,mh,mp=map(int,T[1].split()[1:])
    if g+e+l!=cnt-2: bad.append(('tGEL',k,g+e+l,cnt))
    te=sum(int(t.split()[2]) for t in T if t.startswith('T '))
    if te!=e: bad.append(('tE',k))
    if k<10000:
        tot+=cnt
        Ctot+=s2+((first-prevlast)**2 if prevlast else 0)
        gs=[int(h[1]) for h in H]+([first-prevlast] if prevlast else [])
        maxg=max(maxg,max(gs))
        for t in tail:
            tail[t]+=sum(int(h[2]) for h in H if int(h[1])>=t)+(1 if prevlast and first-prevlast>=t else 0)
    prevlast=last
print('pi',tot,'C',Ctot,'maxg',maxg,tail)
print('bad',bad[:20],len(bad))
