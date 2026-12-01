# The x - T map J(F_p)/2J(F_p) -> (F_p[T]/F)^*/squares (injective for an odd-degree model; Cassels, Schaefer): the F_2-rank
# of the images of the 9 known points P_i - oo bounds the rank of the subgroup they generate from below. No group law used.
# Run: python3 descent_map_single_prime.py 7 11 13 7703   Expected: rank 4 at p=7703 (stored: descent_map_single_prime.out).
import sys, random
from jacobian_cantor import F, PTS, trim, padd, psub, pmul, pdivmod, pmod, monic, xgcd, legendre
from fractions import Fraction as Fr

def ppow_mod(a,e,m,p):
    r=[1]; a=pmod(a,m,p)
    while e:
        if e&1: r=pmod(pmul(r,a,p),m,p)
        a=pmod(pmul(a,a,p),m,p); e>>=1
    return r

def factor(f,p):
    f=monic([c%p for c in f],p); facs=[]
    for a in range(p):          # linear factors (F is squarefree mod good p)
        while len(f)>1 and sum(c*pow(a,i,p) for i,c in enumerate(f))%p==0:
            facs.append([(-a)%p,1]); f,_=pdivmod(f,[(-a)%p,1],p)
    rest=[f] if len(f)>1 else []
    out=[]
    while rest:
        g=rest.pop(); d=len(g)-1
        # irreducible iff gcd(T^{p^k}-T, g)=1 for k<=d/2
        split=None
        for k in range(1,d//2+1):
            h=xgcd(psub(ppow_mod([0,1],p**k,g,p),[0,1],p),g,p)[0]
            if len(h)>1: split=(h,k); break
        if split is None: out.append(g); continue
        h,k=split
        if len(h)-1==k:
            out.append(h); q=pdivmod(g,h,p)[0]
            if len(q)>1: rest.append(q)
            continue
        while True:   # equal-degree splitting of h (all factors of degree k), Cantor-Zassenhaus
            r=[random.randrange(p) for _ in range(len(h)-1)]
            w=psub(ppow_mod(r,(p**k-1)//2,h,p),[1],p)
            s=xgcd(w,h,p)[0] if w else h
            if 1<len(s)<len(h): rest+=[s,pdivmod(h,s,p)[0]]; break
        q=pdivmod(g,h,p)[0]
        if len(q)>1: rest.append(q)
    return facs+out

def chi(a,g,p):
    # quadratic character of a mod g in F_p[T]/(g) = F_{p^d}
    d=len(g)-1; a=pmod(a,g,p)
    if not a: return 0
    r=ppow_mod(a,(p**d-1)//2,g,p)
    return 0 if r==[1] else 1   # 0 = square, 1 = non-square (additive F_2)

def rank2(rows):
    rows=[int(''.join(map(str,r)),2) for r in rows]; rk=0
    basis=[]
    for r in rows:
        for b in basis: r=min(r,r^b)
        if r: basis.append(r)
    return len(basis)

def _main():
  for p in map(int,sys.argv[1:]):
      facs=factor(F,p)
      prod=[1]
      for g in facs: prod=pmul(prod,g,p)
      assert prod==[c%p for c in F]
      rows=[]
      for X,Y in PTS:
          X=Fr(X)
          if X.denominator%p==0: continue
          x=X.numerator*pow(X.denominator,-1,p)%p
          row=[]; bad=None
          for j,g in enumerate(facs):
              a=pmod([x,p-1],g,p)        # x - T
              if not a: bad=j; row.append(None)
              else: row.append(chi(a,g,p))
          if bad is not None:            # Weierstrass reduction: norm of image is a square
              row[bad]=sum(c for c in row if c is not None)%2
          if sum(row)%2: print("NORMFAIL",p,X,Y,facs,row)
          rows.append(row)
      print(f"p={p}: factor degrees {[len(g)-1 for g in facs]}, dim J(F_p)[2]={len(facs)-1}, "
            f"rank of x-T images = {rank2(rows)}")

if __name__=="__main__": _main()
