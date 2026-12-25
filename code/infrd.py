#!/usr/bin/env python3
"""inf of R_D(x)/log x over [XLO, XHI] from the record runs printed by combine.py (REC lines).
R_D(x) is constant between record steps and jumps by one at the step prime, so the infimum is
min( R(XHI)/log XHI , min over step primes q in (XLO,XHI] of (R just below q)/log q , R(XLO)/log XLO )."""
import sys, subprocess, math
comb=sys.argv[1]; XLO=int(sys.argv[2]); XHI=int(sys.argv[3])
recs={}; RX={}
for l in open(comb):
    t=l.split()
    if not t: continue
    if t[0]=='REC':
        D=int(t[1]); L=[]
        for item in t[2:]:
            a,b=item.split('@'); s,pb=b.split('(prev'); L.append((int(s),int(a),int(pb.rstrip(')'))))
        recs[D]=L
    if t[0]=='RX': RX[int(t[1])]={int(kv.split(':')[0]):int(kv.split(':')[1]) for kv in t[2:]}
RLO={}
for l in open(sys.argv[4] if len(sys.argv)>4 else 'b_1e11.txt'):
    t=l.split()
    if t and t[0]=='XD' and int(t[1])==XLO: RLO[int(t[2])]=int(t[4])
def nth(s,m): return int(subprocess.check_output(['./helper','nth',str(s),str(m)]).split()[0])
for D in sorted(recs):
    cands=[]
    steps=[]
    for (s,L,pb) in recs[D]:
        # step primes: for r=pb..L-1 the run reaches r+1 primes at q_r ; first one is the binding one
        q=nth(s,pb+1)
        steps.append((q,pb))
    # value at XLO: largest R reached at a step prime <= XLO
    Rlo=RLO[D]
    Rhi=RX[XHI][D]
    cands.append((Rlo/math.log(XLO),'XLO',XLO,Rlo))
    cands.append((Rhi/math.log(XHI),'XHI',XHI,Rhi))
    for (q,pb) in steps:
        if XLO<q<=XHI: cands.append((pb/math.log(q),'below',q,pb))
    v=min(cands)
    print('INF D=%d  %d/log(%d) = %.12f   [%s]'%(D,v[3],v[2],v[0],v[1]))
