# Rank >= 4 without descent: at a totally split prime p with #J = 2^a m (m odd), H_2 = <m D_i> has |H_2[2]| = 16, so the
# D_i are independent mod 2. Input p:#J. Run: python3 rank_lower_bound_split_prime.py 7703:58641216
# Expected: "|H_2|=64, |H_2[2]|=16 -> dim 4" (stored: rank_lower_bound_split_prime.out).
import sys
from jacobian_cantor import Jac, PTS, closure
from fractions import Fraction as Fr
for arg in sys.argv[1:]:
    p,N=map(int,arg.split(':'))
    J=Jac(p); gens=[]
    for X,Y in PTS:
        if Fr(X).denominator%p==0 or Fr(Y).denominator%p==0: continue
        gens.append(J.pt(X,Y))
    assert all(J.mul(N,g)==J.O for g in gens), "N*D != 0"
    a=(N & -N).bit_length()-1; m=N>>a
    Q=[J.mul(m,g) for g in gens]
    assert all(J.mul(1<<a,q)==J.O for q in Q)
    H=closure(J,Q)
    h2=sum(1 for D in H if J.add(D,D)==J.O)
    J2=None
    print(f"p={p}: #J={N}=2^{a}*{m}, |H_2|={len(H)}, |H_2[2]|={h2} -> dim {h2.bit_length()-1}")
