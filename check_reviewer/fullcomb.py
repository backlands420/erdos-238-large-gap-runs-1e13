import sys
exec(open('/tmp/revgap/work/compare.py').read().split('allok=True')[0].split("nsame=0")[0])
exec('def rc'+open('/tmp/revgap/work/compare.py').read().split('def rc')[1].split('allok=True')[0])
Ds=[2,4,6,8,10,12,14,16,18,20,30,40,50,60,80,100]
prev=None; cnt=0;S2=0;maxg=0;G=E=Lc=0;mt=0;mtp=0;th={}
run={D:[0,0,0,0] for D in Ds}  # best,beststart,cur,curst
cur=rc(0)
for k in range(10000):
    c=cur; nxt=rc(k+1)
    cnt+=c['cnt']; S2+=c['S2']
    if prev: g0=c['first']-prev['last']; S2+=g0*g0; maxg=max(maxg,g0)
    maxg=max(maxg,max(c['H']))
    G+=c['G'];E+=c['E'];Lc+=c['L']
    if c['mh']>mt: mt,mtp=c['mh'],c['mp']
    for (x,y,z) in [(c['l2'],c['l1'],nxt['f1']),(c['l1'],nxt['f1'],nxt['f2'])]:
        d1,d2=y-x,z-y
        if d2>d1: G+=1
        elif d2<d1: Lc+=1
        else:
            E+=1
            if d1>mt: mt,mtp=d1,x
    for D in Ds:
        r=run[D]; seen,pre,suf,sufst,bd,nrec=c['F'][D]
        joined = prev is not None and c['first']-prev['last']>D
        if not seen:
            if joined: r[2]+=c['cnt']
            else: r[2],r[3]=c['cnt'],c['first']
            continue
        cands=[]
        if not joined and r[2]>0: cands.append((r[2],r[3]))
        cands.append(((r[2]+pre) if joined else pre, r[3] if joined else c['first']))
        cands+=[(L_,s0) for (s0,L_) in c['R'][D]]
        for (L_,s0) in cands:
            if L_>r[0]: r[0],r[1]=L_,s0
        r[2],r[3]=suf,sufst
    if k+1 in (1000,10000):
        print('X',(k+1)*10**9,'pi',cnt,'C',S2,'maxgap',maxg,'G',G,'E',E,'L',Lc,'sum',G+E+Lc,'maxtie',mt,mtp)
        print('R',' '.join('%d:%d'%(D,max(run[D][0],run[D][2])) for D in Ds))
        print('Rstart',' '.join('%d:%d'%(D,run[D][1] if run[D][0]>=run[D][2] else run[D][3]) for D in Ds))
    prev=c; cur=nxt
