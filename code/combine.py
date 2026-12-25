#!/usr/bin/env python3
"""Combine chunk files from pg into the #233 and #238 results. Usage: combine.py CHUNKDIR [EXACT_UPTO_X]
EXACT_UPTO_X: below this x the #233 maximum is taken from seqb (exact per N); above it, rigorous sub-block bounds are used."""
import sys, os, math, json
d=sys.argv[1]; XEX=int(sys.argv[2]) if len(sys.argv)>2 else 10**10
Ds=[2,4,6,8,10,12,14,16,18,20,30,40,50,60,80,100]
def read(k):
    fn=os.path.join(d,'c%06d.txt'%k)
    if not os.path.exists(fn): return None
    L=open(fn).read().split('\n')
    if 'E' not in L: return None
    c={'S':[], 'H':{}, 'F':{}, 'R':{D:[] for D in Ds}}
    for l in L:
        t=l.split()
        if not t: continue
        if t[0]=='K': c['a'],c['b'],c['cnt'],c['first'],c['last']=map(int,t[2:7])
        elif t[0]=='S': c['S'].append((int(t[2]),int(t[3])))
        elif t[0]=='H': c['H'][int(t[1])]=int(t[2])
        elif t[0]=='F': c['F'][int(t[1])]=tuple(map(int,t[2:8]))
        elif t[0]=='R': c['R'][int(t[1])].append((int(t[2]),int(t[3])))
    return c
st={D:{'cur':0,'curst':0,'best':0,'bestst':0,'bad':0,'recs':[]} for D in Ds}
npr=0; C=0; last=0; hist={}
out={'pi':{}, 'R':{}, 'C_at_x':{}, 'subbounds':[]}
Umax=0.0; UmaxAt=None; Lmax=0.0; LmaxAt=None
k=0
KMAX=int(sys.argv[3]) if len(sys.argv)>3 else 10**9
while True:
    c=read(k) if k<KMAX else None
    if c is None: break
    if c['cnt']>0:
        g0 = c['first']-last if last else None
        # 233: sub-blocks
        a=c['a']; sub=(c['b']-c['a'])//len(c['S'])
        for s,(sc,s2) in enumerate(c['S']):
            if sc==0: continue
            Nprev=npr-1 if npr>0 else 0
            add=s2
            if s==min(i for i,(x,_) in enumerate(c['S']) if x>0) and g0 is not None: add+=g0*g0  # boundary gap belongs to first nonempty sub-block
            C+=add; npr+=sc
            N=npr-1
            xs=a+(s+1)*sub
            if xs>XEX and Nprev>=100:
                n0=Nprev+1
                U=C/(n0*math.log(n0)**2); Lv=C/(N*math.log(N)**2)
                if U>Umax: Umax,UmaxAt=U,(n0,N,xs)
                if Lv>Lmax: Lmax,LmaxAt=Lv,(N,xs)
        if g0 is not None: hist[g0]=hist.get(g0,0)+1
        for g,v in c['H'].items(): hist[g]=hist.get(g,0)+v
        # 238
        for D in Ds:
            S=st[D]; seen,pre,suf,sufst,bad,nrec=c['F'][D]
            S['bad']+=bad
            def close(L,s0):
                if L>S['best']:
                    S['recs'].append((s0,L,S['best'])); S['best']=L; S['bestst']=s0
            if g0 is not None and g0<=D: S['bad']+=1
            if g0 is not None and g0>D:
                if seen: close(S['cur']+pre,S['curst']); 
                else: S['cur']+=suf; continue
            else:
                if S['cur']>0: close(S['cur'],S['curst'])
                if seen: close(pre,c['first'])
                else: S['cur'],S['curst']=suf,c['first']; continue
            for (s0,L) in c['R'][D]: close(L,s0)
            S['cur'],S['curst']=suf,sufst
        last=c['last']
    xb=c['b']
    if xb in (10**j for j in range(3,16)):
        out['pi'][xb]=npr; out['C_at_x'][xb]=C
        out['R'][xb]={D:(max(st[D]['best'],st[D]['cur']), st[D]['bestst'] if st[D]['best']>=st[D]['cur'] else st[D]['curst'], st[D]['bad']) for D in Ds}
    k+=1
X=xb
print('chunks',k,'X',X,'pi',npr,'N',npr-1,'C',C)
for x in sorted(out['pi']): print('PI',x,out['pi'][x],'C',out['C_at_x'][x])
for x in sorted(out['R']):
    print('RX',x,' '.join('%d:%d'%(D,out['R'][x][D][0]) for D in Ds)); print('BX',x,' '.join('%d:%d'%(D,out['R'][x][D][2]) for D in Ds))
xm=max(out['R'])
for D in Ds: print('RD',xm,D,'R',out['R'][xm][D][0],'start',out['R'][xm][D][1],'B',out['R'][xm][D][2])
for D in Ds: print('REC',D,' '.join('%d@%d(prev%d)'%(L,s0,pb) for (s0,L,pb) in st[D]['recs'] if s0>=10**6 or L>pb))
print('U233 sup bound (x>%d):'%XEX,Umax,UmaxAt)
print('L233 attained lower:',Lmax,LmaxAt)
print('Gmax',max(hist))
for H in [100,200,300,400,500,600,700,800]:
    print('TAIL',H,sum(v for g,v in hist.items() if g>=H),sum(v*g*g for g,v in hist.items() if g>=H))
json.dump({'hist':hist},open('hist_%d.json'%X,'w'))
