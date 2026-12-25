#!/usr/bin/env python3
"""Combine pg218 chunk files: counts over indices n with p_n <= x of d_{n+1} > d_n (G), = (E), < (L), at x = 10^j."""
import sys, os
d=sys.argv[1]; KMAX=int(sys.argv[2])
G=E=L=0; th={}; maxh=0; maxp=0; prev2=prev1=0  # last two primes of previous chunk
k=0; rows=[]; snaps={}
def cmp(a,b,c):
    global G,E,L,maxh,maxp
    d1,d2=b-a,c-b
    if d2>d1: G+=1
    elif d2<d1: L+=1
    else:
        E+=1; th[d1]=th.get(d1,0)+1
        if d1>maxh: maxh,maxp=d1,a
npi=0
pendG=pendE=pendL=0
while k<KMAX:
    fn=os.path.join(d,'t%06d.txt'%k)
    if not os.path.exists(fn): break
    Ls=open(fn).read().split('\n')
    K=list(map(int,Ls[0].split()[2:])); a,b,cnt,f1,f2,l2,l1=K
    Cc=list(map(int,Ls[1].split()[1:])); g,e,l,mh,mp=Cc
    if prev1:   # boundary triples belong to previous chunk's x-range (p_n in previous chunk)
        cmp(prev2,prev1,f1); cmp(prev1,f1,f2)
    # report for previous chunk end now complete
    if k>0 and a in [10**j for j in range(9,14)]:
        rows.append((a,npi,G,E,L,maxh,maxp)); snaps[a]=dict(th)
    G+=g;E+=e;L+=l
    for t in Ls[2:]:
        if t.startswith('T '): h,v=map(int,t.split()[1:]); th[h]=th.get(h,0)+v
    if mh>maxh: maxh,maxp=mh,mp
    npi+=cnt; prev2,prev1=l2,l1; k+=1
print('chunks',k,'(last x range ends at %d; boundary triples of the final chunk need the next chunk)'%(k*10**9))
for (x,pi,g,e,l,mh,mp) in rows:
    print('X %d pi %d G %d E %d L %d sum %d weakasc %.12f weakdesc %.12f diff %+.12f maxtie %d at %d'%(x,pi,g,e,l,g+e+l,(g+e)/pi,(l+e)/pi,(g-l)/pi,mh,mp))
for x in sorted(snaps):
    print('TOPTIES x=%d'%x, sorted(snaps[x].items(),key=lambda kv:-kv[1])[:10])
