# Paper, Section 8: separate re-implementation of the Stage-A lifting (first 6 lifts of the run
# in sieve/logs/stage_a.log). Run here: python3 recheck_first_six_lifts.py (needs numpy).
# Input: main_sieve_tables_848_primes.txt.gz, the per-prime tables printed by the main sieve with
# main_sieve_dump_commands.patch (command rdump2). Expected: #S = 64, 213, 327, 796, 15, 12, and at
# the end S == W mod B. Stored output: recheck_first_six_lifts.out.
# The tables themselves are checked against recheck_stage_a_tables.gp at 5 primes.
import sys, itertools, gzip, numpy as np
TABLES = 'main_sieve_tables_848_primes.txt.gz'
from collections import defaultdict
L = {2:2, 3:2, 5:1, 7:1, 29:1}          # target levels
order = [(2,2),(3,1),(3,2),(5,1),(7,1),(29,1)]
expect = [64,213,327,796,15,12]
qs = []   # each: dict l -> list of HNF (index level-1), allowed: list of dict l->vec(at target level)
cur = None
for line in gzip.open(TABLES, 'rt'):
    w = line.split()
    if w[0] == 'N': continue
    if w[0] == 'Q':
        cur = {'q': int(w[1]), 'ls': [], 'H': {}, 'A': []}; qs.append(cur); continue
    if w[0] == 'H':
        l, b = int(w[1]), int(w[2]); nums = list(map(int, w[3:]))
        cur['ls'].append(l)
        cur['H'][l] = [np.array(nums[16*k:16*k+16], dtype=np.int64).reshape(4,4) for k in range(b)]
        continue
    if w[0] == 'A':
        nums = list(map(int, w[1:])); cur['A'].append({l: tuple(nums[4*i:4*i+4]) for i, l in enumerate(cur['ls'])})
qs = [q for q in qs if q['ls']]
print('useful primes:', sum(1 for _ in gzip.open(TABLES, 'rt') if _.startswith('Q')), ' with comps in {2,3,5,7,29}:', len(qs))
def red(H, V):            # canonical reduction of rows of V (N,4) modulo the row-HNF H (upper triangular)
    V = V.copy()
    for i in range(4):
        qd = np.floor_divide(V[:, i], H[i, i])
        V -= qd[:, None] * H[i][None, :]
    return V
def key_rows(V): return [tuple(r) for r in V]
W = [(1,0,0,0),(-1,0,0,0),(0,1,0,0),(0,-1,0,0),(0,0,1,0),(0,0,-1,0),(0,0,0,1),(0,0,0,-1),(1,1,1,1),(-1,-1,-1,-1),(1,0,2,2),(-1,1,1,-1)]
lev = {2:1, 3:0, 5:0, 7:0, 29:0}
S = [{2: np.array(v), 3: np.zeros(4,int), 5: np.zeros(4,int), 7: np.zeros(4,int), 29: np.zeros(4,int)}
     for v in [(1,0,0,0),(0,1,0,0),(0,0,1,0),(0,0,0,1),(1,1,1,1)]]
for step, (l, b) in enumerate(order):
    lev[l] = b
    tests = []
    for q in qs:
        if l not in q['ls']: continue
        others = [k for k in q['ls'] if k != l and lev[k] > 0]
        Hl = q['H'][l][b-1]
        allowed = defaultdict(set)
        for t in q['A']:
            part = tuple(tuple(red(q['H'][k][lev[k]-1], np.array([t[k]]))[0]) for k in others)
            allowed[part].add(tuple(red(Hl, np.array([t[l]]))[0]))
        tests.append((q, others, Hl, allowed))
    pl, plb = l**(b-1), l**b
    T = np.array(list(itertools.product(range(l), repeat=4)), dtype=np.int64)
    newS = []
    for a in S:
        V = (a[l][None, :] + pl * T) % plb
        ok = np.ones(len(V), dtype=bool)
        for (q, others, Hl, allowed) in tests:
            part = tuple(tuple(red(q['H'][k][lev[k]-1], a[k][None, :] % (k**lev[k]))[0]) for k in others)
            al = allowed.get(part, set())
            cls = red(Hl, V[ok])
            m = np.array([tuple(c) in al for c in cls], dtype=bool)
            idx = np.nonzero(ok)[0]; ok[idx[~m]] = False
            if not ok.any(): break
        for v in V[ok]:
            na = dict(a); na[l] = v; newS.append(na)
    S = newS
    wres = set(tuple(tuple(np.array(w) % (k**lev[k])) for k in (2,3,5,7,29)) for w in W)
    sres = set(tuple(tuple(a[k] % (k**lev[k])) for k in (2,3,5,7,29)) for a in S)
    print(f'lift l={l} to {b}: tests={len(tests)} #S={len(S)} (main run: {expect[step]})  #Wmod={len(wres)} all W survive={wres <= sres}  S==W mod B: {sres == wres}', flush=True)
