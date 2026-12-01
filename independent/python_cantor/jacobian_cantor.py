# Own Cantor arithmetic on J(F_p) in Python (also the library for the other scripts). For each odd good p >= 7: #J by
# point count, for p < 100 also full enumeration of J(F_p); |H|, |H[2]|, |H[3]| for H = <reductions of the 9 known points>.
# Run: python3 jacobian_cantor.py 7 11 13 17 19 23   Expected: #J(F_7)=107, #J(F_11)=178 (stored: jacobian_cantor.out).
import sys
from fractions import Fraction as Fr

F = [15625, 2500, 0, -125, 0, 1]          # X^5 - 125 X^3 + 2500 X + 15625, low -> high
PTS = [(-10,125),(-5,125),(0,125),(5,125),(10,125),(15,625),(35,6875),
       (Fr(100,9),Fr(1975*25,243)),(Fr(-31,4),Fr(5207*25,800))]
for X,Y in PTS:
    assert Fr(Y)**2 == sum(Fr(c)*Fr(X)**i for i,c in enumerate(F)), (X,Y)

def trim(a):
    while a and a[-1] == 0: a.pop()
    return a
def padd(a,b,p):
    n=max(len(a),len(b)); return trim([((a[i] if i<len(a) else 0)+(b[i] if i<len(b) else 0))%p for i in range(n)])
def pneg(a,p): return [(-c)%p for c in a]
def psub(a,b,p): return padd(a,pneg(b,p),p)
def pmul(a,b,p):
    if not a or not b: return []
    r=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        if x:
            for j,y in enumerate(b): r[i+j]=(r[i+j]+x*y)%p
    return trim(r)
def pdivmod(a,b,p):
    a=a[:]; q=[0]*max(0,len(a)-len(b)+1); inv=pow(b[-1],p-2,p)
    while len(a)>=len(b) and a:
        c=a[-1]*inv%p; k=len(a)-len(b); q[k]=c
        for j,y in enumerate(b): a[k+j]=(a[k+j]-c*y)%p
        trim(a)
    return trim(q),a
def pmod(a,b,p): return pdivmod(a,b,p)[1]
def monic(a,p):
    inv=pow(a[-1],p-2,p); return [c*inv%p for c in a]
def xgcd(a,b,p):
    # returns (g,s,t) with g monic = s a + t b
    r0,r1,s0,s1,t0,t1=a,b,[1],[],[],[1]
    while r1:
        q,r=pdivmod(r0,r1,p)
        r0,r1=r1,r
        s0,s1=s1,psub(s0,pmul(q,s1,p),p)
        t0,t1=t1,psub(t0,pmul(q,t1,p),p)
    inv=pow(r0[-1],p-2,p)
    return [c*inv%p for c in r0],[c*inv%p for c in s0],[c*inv%p for c in t0]

class Jac:
    def __init__(s,p):
        s.p=p; s.f=[c%p for c in F]; s.O=((1,),())
    def norm(s,u,v):
        p=s.p; u=monic(u,p); v=pmod(v,u,p); return (tuple(u),tuple(v))
    def reduce(s,u,v):
        p=s.p; v=pmod(v,u,p)
        while len(u)-1>2:
            u2,r=pdivmod(psub(s.f,pmul(v,v,p),p),u,p); assert not r
            u=u2; v=pmod(pneg(v,p),u,p)
        return s.norm(u,v)
    def add(s,D1,D2):
        p=s.p; u1,v1=list(D1[0]),list(D1[1]); u2,v2=list(D2[0]),list(D2[1])
        d1,e1,e2=xgcd(u1,u2,p)
        d,c1,c2=xgcd(d1,padd(v1,v2,p),p)
        uu,r=pdivmod(pmul(u1,u2,p),pmul(d,d,p),p); assert not r
        num=padd(padd(pmul(pmul(c1,e1,p),pmul(u1,v2,p),p),pmul(pmul(c1,e2,p),pmul(u2,v1,p),p),p),
                 pmul(c2,padd(pmul(v1,v2,p),s.f,p),p),p)
        vv,r=pdivmod(num,d,p); assert not r
        return s.reduce(uu,vv)
    def neg(s,D): return (D[0],tuple(pneg(list(D[1]),s.p)))
    def valid(s,D):
        u,v=list(D[0]),list(D[1]); p=s.p
        return u[-1]==1 and len(u)-1<=2 and len(v)<len(u) and not pmod(psub(pmul(v,v,p),s.f,p),u,p)
    def pt(s,X,Y):
        p=s.p; X=Fr(X); Y=Fr(Y)
        x=X.numerator*pow(X.denominator,-1,p)%p; y=Y.numerator*pow(Y.denominator,-1,p)%p
        return s.norm([(-x)%p,1],[y] if y else [])
    def mul(s,n,D):
        R=s.O; Q=D
        while n:
            if n&1: R=s.add(R,Q)
            n>>=1
            if n: Q=s.add(Q,Q)
        return R

def legendre(a,p):
    a%=p
    return 0 if a==0 else (1 if pow(a,(p-1)//2,p)==1 else -1)

def enumerate_J(J):
    # all reduced divisors (Mumford pairs) over F_p
    p=J.p; f=J.f; out=[J.O]
    fx=lambda x: sum(c*pow(x,i,p) for i,c in enumerate(f))%p
    sq={}
    for y in range(p): sq.setdefault(y*y%p,[]).append(y)
    for a in range(p):
        for y in sq.get(fx(a),[]): out.append(((-a%p,1),(y,) if y else ()))
    for b in range(p):
        for c in range(p):
            u=[c,b,1]
            # v = v1 x + v0 with v^2 = f mod u: brute force over v0, solve v1? just brute force p^2
            fm=pmod(f,u,p)  # r1 x + r0
            fm=fm+[0]*(2-len(fm))
            # v^2 mod u = (v1^2 x^2 + 2v0v1 x + v0^2) mod (x^2+bx+c)
            #           = x(2v0v1 - b v1^2) + (v0^2 - c v1^2)
            for v1 in range(p):
                for v0 in range(p):
                    if (2*v0*v1-b*v1*v1-fm[1])%p==0 and (v0*v0-c*v1*v1-fm[0])%p==0:
                        out.append((tuple(u),tuple(trim([v0,v1]))))
    return out

def count_J_pointcount(p):
    # #J = (N1^2 + N2)/2 - p for genus 2, N_k = #C(F_{p^k}) incl. the point at infinity
    f=[c%p for c in F]
    N1=1+sum(1+legendre(sum(c*pow(x,i,p) for i,c in enumerate(f)),p) for x in range(p))
    # F_{p^2} = F_p[i]/(i^2 - n), n non-residue
    n=next(a for a in range(2,p) if legendre(a,p)==-1)
    def m2(a,b): return ((a[0]*b[0]+n*a[1]*b[1])%p,(a[0]*b[1]+a[1]*b[0])%p)
    def pw(a,e):
        r=(1,0)
        while e:
            if e&1: r=m2(r,a)
            a=m2(a,a); e>>=1
        return r
    N2=1
    for x0 in range(p):
        for x1 in range(p):
            z=(x0,x1); val=(0,0); zp=(1,0)
            for c in f:
                val=((val[0]+c*zp[0])%p,(val[1]+c*zp[1])%p); zp=m2(zp,z)
            if val==(0,0): N2+=1
            else: N2+= 2 if pw(val,(p*p-1)//2)==(1,0) else 0
    return (N1*N1+N2)//2-p, N1, N2

def closure(J,gens):
    H={J.O}; frontier=[J.O]
    while frontier:
        new=[]
        for h in frontier:
            for g in gens:
                k=J.add(h,g)
                if k not in H: H.add(k); new.append(k)
        frontier=new
    return H

if __name__=="__main__":
    for p in map(int,sys.argv[1:]):
        J=Jac(p)
        nJ,N1,N2=count_J_pointcount(p)
        gens=[J.pt(X,Y) for X,Y in PTS]
        line=f"p={p}: #J via point count N1={N1},N2={N2} -> {nJ}"
        if p<100:
            allJ=enumerate_J(J); line+=f"; #Mumford pairs={len(allJ)}"
            assert all(J.valid(D) for D in allJ)
            JT=set(allJ)
            assert len(JT)==len(allJ)==nJ
            Jt2=sum(1 for D in allJ if J.add(D,D)==J.O)
            line+=f"; |J(F_p)[2]|={Jt2}"
        assert all(J.mul(nJ,g)==J.O for g in gens)
        H=closure(J,gens)
        assert all(J.valid(D) for D in H)
        assert nJ % len(H)==0
        h2=sum(1 for D in H if J.add(D,D)==J.O)
        h3=sum(1 for D in H if J.add(J.add(D,D),D)==J.O)
        line+=f"; |H|={len(H)}, |H[2]|={h2}, |H[3]|={h3}"
        print(line, flush=True)
