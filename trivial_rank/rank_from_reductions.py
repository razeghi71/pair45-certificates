"""Joint F_ell-rank of trivial-point classes in prod_p Cl^0(./F_p) / ell.
Usage: python3 rank_from_reductions.py out1 [out2 ...]   (outputs of trivial_points.m, same curve and MODE, any primes)
For each label (A: P_i - P_0; s/t/st: P_i - inv(P_i)) prints the F_ell-rank of the span of the
zero points Z (first nZ classes) and of all trivial points, ell in {2,3,5,7}.
Torsion: J(Q)_tors embeds into J(F_p) for good odd p, so #J(Q)_tors | gcd_p h_p; in
general rank >= (F_ell-rank) - min_p dim J(F_p)[ell], and the correction is 0 when ell does not
divide gcd_p h_p."""
import sys, re, ast
from math import gcd
inv, vec, h, nZ, gen = {}, {}, {}, None, {}
for fn in sys.argv[1:]:
    for line in open(fn):
        if line.startswith('PTS'):
            nZ = int(re.search(r'nZ (\d+)', line)[1]) if 'nZ' in line else nZ
        if 'nZ' in line and nZ is None: nZ = int(re.search(r'nZ (\d+)', line)[1])
        if line.startswith('P '):
            m = re.match(r'P (\d+) g (\d+) inv (\[.*?\]) h (\d+)', line)
            p = int(m[1]); inv[p] = ast.literal_eval(m[3]); h[p] = int(m[4]); gen[p] = int(m[2])
        elif line.startswith('V '):
            a = line.split(None, 4)
            if len(a) < 5 or not a[4].strip().endswith(']'): continue
            vec.setdefault(a[2], {}).setdefault(int(a[1]), {})[int(a[3])] = ast.literal_eval(a[4])
def rank_mod(rows, ell):
    A = [r[:] for r in rows]; rk = 0
    for c in range(len(A[0]) if A else 0):
        piv = next((r for r in range(rk, len(A)) if A[r][c] % ell), None)
        if piv is None: continue
        A[rk], A[piv] = A[piv], A[rk]
        iv = pow(A[rk][c], -1, ell); A[rk] = [(x * iv) % ell for x in A[rk]]
        for r in range(len(A)):
            if r != rk and A[r][c] % ell:
                t = A[r][c]; A[r] = [(x - t * y) % ell for x, y in zip(A[r], A[rk])]
        rk += 1
    return rk
# bad reduction shows up as a genus drop over F_p: drop those primes
G = max(gen.values())
bad = sorted(p for p in gen if gen[p] < G)
for p in bad: del inv[p]; del h[p]
if bad: print("dropped primes with genus <", G, ":", bad)
T = 0
for p in h: T = gcd(T, h[p])
print("primes", sorted(h), "gcd h_p =", T, "nZ =", nZ)
for lab in vec:
    n = max(len(vec[lab][p]) for p in vec[lab])
    ps = sorted(p for p in vec[lab] if len(vec[lab][p]) == n and p in inv)  # drop truncated
    out = []
    for ell in (2, 3, 5, 7):
        rows = [[] for _ in range(n)]
        for p in ps:
            cols = [j for j, e in enumerate(inv[p]) if e and e % ell == 0]
            for i in range(n): rows[i] += [vec[lab][p][i + 1][j] % ell for j in cols]
        if not rows[0]: out.append(f"l={ell}:-"); continue
        tl = 0 if T % ell else min(sum(1 for e in inv[p] if e and e % ell == 0) for p in ps)
        star = f"-{tl}" if tl else ""
        out.append(f"l={ell}:{rank_mod(rows[:nZ], ell)}/{rank_mod(rows, ell)}{star}")
    print(f"[{lab}] Z/all:", "  ".join(out), " (-t: subtract t >= dim J(Q)[ell] = min_p dim J(F_p)[ell])")
