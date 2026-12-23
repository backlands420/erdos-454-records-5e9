"""Spot check of the claimed records with external tools: primecount (pi(x)) for the index n of p_n,
and deterministic Miller-Rabin for neighbouring primes; recomputes S_n(i) = p_{n+i}+p_{n-i}-2p_n for small i
and checks that the claimed value is attained at the claimed argmin when argmin_i is small (<= 50).
This does NOT check minimality over all i (that is what the two C programs do)."""
import sys, re
from primecountpy import prime_pi
def mr(n):
    if n<2: return False
    for p in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n%p==0: return n==p
    d=n-1; s=0
    while d%2==0: d//=2; s+=1
    for a in (2,3,5,7,11,13,17,19,23,29,31,37):
        x=pow(a,d,n)
        if x in (1,n-1): continue
        for _ in range(s-1):
            x=x*x%n
            if x==n-1: break
        else: return False
    return True
def nxt(p):
    q=p+1
    while not mr(q): q+=1
    return q
def prv(p):
    q=p-1
    while not mr(q): q-=1
    return q
ok=True
for line in open(sys.argv[1]):
    m=re.match(r"record n=(\d+) p_n=(\d+) M_n=(-?\d+) argmin_i=(\d+)",line)
    if not m: continue
    n,p,M,a=map(int,m.groups())
    if n<1000: continue
    good = mr(p) and prime_pi(p)==n
    if a<=50:
        up=[p]; dn=[p]
        for _ in range(a): up.append(nxt(up[-1])); dn.append(prv(dn[-1]))
        S=[up[i]+dn[i]-2*p for i in range(1,a+1)]
        good = good and S[-1]==M and min(S)==M
    print(("OK  " if good else "BAD ")+line.strip()); ok&=good
print("ALL OK" if ok else "SOME FAILED")
