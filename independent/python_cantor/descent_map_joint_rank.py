# Joint x - T images over all good primes 7 <= p < N: the map G/2G -> prod_p J(F_p)/2J(F_p) has image of dimension
# <= dim G/2G = rank (J(Q)[2] = 0). Rows = points, columns = (p, factor) characters. Run: python3 descent_map_joint_rank.py 200
# Expected: "joint rank of all 9 points: 4", reached by the 4 points X = -10, -5, 0, 5 (stored: descent_map_joint_rank.out).
import sys, itertools
import descent_map_single_prime as D   # reuses factor/chi
from jacobian_cantor import F, PTS
from fractions import Fraction as Fr
def rows_at(p):
    facs=D.factor(F,p); rows=[]
    for X,Y in PTS:
        X=Fr(X); x=X.numerator*pow(X.denominator,-1,p)%p
        row=[]; bad=None
        for j,g in enumerate(facs):
            a=D.pmod([x,p-1],g,p)
            if not a: bad=j; row.append(None)
            else: row.append(D.chi(a,g,p))
        if bad is not None: row[bad]=sum(c for c in row if c is not None)%2
        rows.append(row)
    return rows
def rank(vecs):
    basis=[]
    for r in vecs:
        for b in basis: r=min(r,r^b)
        if r: basis.append(r)
    return len(basis)
ps=[p for p in range(7,int(sys.argv[1])) if all(p%q for q in range(2,int(p**.5)+1)) and p not in (29,1009)]
cols=[[] for _ in PTS]
for p in ps:
    R=rows_at(p)
    for i in range(len(PTS)): cols[i]+=R[i]
vec=[int(''.join(map(str,c)),2) for c in cols]
print("primes", len(ps), "joint rank of all 9 points:", rank(vec))
names=['-10','-5','0','5','10','15','35','100/9','-31/4']
for k in range(1,10):
    best=max(itertools.combinations(range(9),k), key=lambda S: rank([vec[i] for i in S]))
    print(k, [names[i] for i in best], rank([vec[i] for i in best]))
