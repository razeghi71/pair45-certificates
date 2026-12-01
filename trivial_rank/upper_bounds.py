"""PROVED upper bounds for the trivial-point span, per isotypic component, for 2 <= k < l <= 7.
Gamma_Z (x) Q is a quotient of A_k (x) A_l, A_n = Q[{0..n-1}] / Q*(1,..,1), because
div(x-a) = R_a - D_x and div(y-b) = C_b - D_y (R_a = sum_b (a,b), C_b = sum_a (a,b)).
The symmetry s: a -> k-1-a acts on A_k with (+1, -1)-multiplicities (ceil(k/2)-1, floor(k/2)).
T = trivial points of value +-1 or +-C(k+l,k); they add at most dim Q[T]^chi to component chi."""
from math import comb, gcd, factorial
from fractions import Fraction as Fr
def bk(z, k):
    r = Fr(1)
    for i in range(k): r *= (z - i)
    return r / factorial(k)
def mult(n):  # (+, -) multiplicities of the reflection on A_n
    return ((n + 1) // 2 - 1, n // 2)
def genus_fg(a, b):  # smooth affine F(X) = G(Y), deg a, b
    return ((a - 1) * (b - 1) + 1 - gcd(a, b)) // 2
print("k l | g(D) d (k-1)(l-1) |T| | components: name dim  Zbound  Tbound")
for k in range(2, 7):
    for l in range(k + 1, 8):
        d = gcd(k, l); g = genus_fg(k, l)
        Z = [(a, b) for a in range(k) for b in range(l)]
        T = [(a, b) for a in (k, -1, k + l, -l - 1) for b in (l, -1, k + l, -k - 1) if bk(a, k) == bk(b, l)]
        ks, ls = mult(k), mult(l)
        ev, el = k % 2 == 0, l % 2 == 0
        # characters: (eps_s, eps_t) where s acts on x-index, t on y-index; group realised on D:
        acts = []
        if ev: acts.append('s')
        if el: acts.append('t')
        if (k - l) % 2 == 0: acts.append('st')
        def zdim(es, et): return (ks[0] if es > 0 else ks[1]) * (ls[0] if et > 0 else ls[1])
        def tdim(cond):  # dim of the subspace of Q[T] where the realised involutions act by cond
            # T is a union of orbits of the realised group; count via character averaging
            import itertools
            gens = {'s': lambda q: (k - 1 - q[0], q[1]), 't': lambda q: (q[0], l - 1 - q[1]),
                    'st': lambda q: (k - 1 - q[0], l - 1 - q[1])}
            grp = [('e', lambda q: q)] + [(a, gens[a]) for a in acts]
            if len(acts) == 3: pass
            tot = 0
            for name, f in grp:
                tot += cond.get(name, 1) * sum(1 for q in T if f(q) == q)
            return Fr(tot, len(grp))
        out = []
        if not acts:
            out.append(("J(D)", g, (k - 1) * (l - 1), (k - 1) * (l - 1) + len(T)))
        elif len(acts) == 1:
            a = acts[0]
            if a == 's': plus = zdim(1, 1) + zdim(1, -1); minus = zdim(-1, 1) + zdim(-1, -1)
            if a == 't': plus = zdim(1, 1) + zdim(-1, 1); minus = zdim(1, -1) + zdim(-1, -1)
            if a == 'st': plus = zdim(1, 1) + zdim(-1, -1); minus = zdim(1, -1) + zdim(-1, 1)
            if a == 's': gq = genus_fg(k // 2, l)
            if a == 't': gq = genus_fg(k, l // 2)
            if a == 'st': gq = g // 2
            out.append((f"J(D/{a})", gq, plus, plus + tdim({'e': 1, a: 1})))
            out.append((f"Prym_{a}", g - gq, minus, minus + tdim({'e': 1, a: -1})))
        else:  # Klein four group: components chi = (eps_s, eps_t)
            gs, gt, gG = genus_fg(k // 2, l), genus_fg(k, l // 2), genus_fg(k // 2, l // 2)
            gst = g + 2 * gG - gs - gt
            dims = {(1, 1): gG, (1, -1): gs - gG, (-1, 1): gt - gG, (-1, -1): gst - gG}
            names = {(1, 1): "J(D/G)", (1, -1): "V(s+,t-)", (-1, 1): "V(s-,t+)", (-1, -1): "V(s-,t-)"}
            for ch in dims:
                cond = {'e': 1, 's': ch[0], 't': ch[1], 'st': ch[0] * ch[1]}
                out.append((names[ch], dims[ch], zdim(*ch), zdim(*ch) + tdim(cond)))
            out.append((f"[J(D/s) g={gs}, J(D/t) g={gt}, J(D/st) g={gst}]", "", "", ""))
        print(f"{k} {l} | {g} {d} {(k-1)*(l-1)} {len(T)} |", "; ".join(f"{n} {a} {b} {c}" for n, a, b, c in out))
