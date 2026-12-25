#!/usr/bin/env python3
"""Check each reported maximizing block with sympy only (independent of primesieve):
every integer from start to end is tested; the primes found must be exactly R consecutive primes,
every adjacent gap > D, and the gaps just before and just after the block must be <= D (maximality)."""
import sys, sympy
rows=[l.split() for l in open(sys.argv[1]) if l.startswith('RD ')]
ends=dict()
ok=True
for t in rows:
    X,D,R,s=int(t[1]),int(t[2]),int(t[4]),int(t[6])
    assert sympy.isprime(s)
    ps=[s]; n=s
    while len(ps)<R:
        n=sympy.nextprime(n); ps.append(n)
    # brute: test every integer between start and end
    cnt=sum(1 for m in range(s,ps[-1]+1) if sympy.isprime(m))
    gaps=[b-a for a,b in zip(ps,ps[1:])]
    before=s-sympy.prevprime(s); after=sympy.nextprime(ps[-1])-ps[-1]
    good = cnt==R and min(gaps)>D and before<=D and after<=D and ps[-1]<=X
    ok &= good
    print('D=%d R=%d first=%d last=%d mingap=%d gap_before=%d gap_after=%d primes_in_span=%d %s'%(D,R,s,ps[-1],min(gaps),before,after,cnt,'OK' if good else 'FAIL'))
print('ALL OK' if ok else 'SOME FAIL')
