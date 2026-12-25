import math,sys
CD='/root/w/gap13/cdir'
X0=int(sys.argv[1]); KM=int(sys.argv[2])
npr=0; C=0; last=0; Umax=0; at=None; worst=[]
for k in range(KM):
    L=[l.split() for l in open(CD+'/c%06d.txt'%k)]
    K=L[0]; cnt,first,lst=map(int,K[4:7])
    S=[(int(t[2]),int(t[3])) for t in L if t[0]=='S']
    g0 = first-last if last else 0
    firstnz=True
    for s,(sc,s2) in enumerate(S):
        if sc==0: continue
        Nprev=max(npr-1,0)
        C+=s2+(g0*g0 if firstnz else 0); firstnz=False; npr+=sc
        xs=k*10**9+(s+1)*10**7
        if xs>X0 and Nprev>=100:
            n0=Nprev+1; U=C/(n0*math.log(n0)**2)
            if U>Umax: Umax,at=U,(n0,npr-1,xs)
            if U>=2.15533: worst.append((U,n0,npr-1,xs))
    last=lst
print("last xs with U>=bound:", max(w[3] for w in worst) if worst else None); print("pi",npr,'C',C,'Umax over x in (%d,%d]:'%(X0,KM*10**9),Umax,at,'#subblocks with U>=2.15533:',len(worst),worst[:10])
