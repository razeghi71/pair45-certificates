# Joint F_2-rank of the images of the 12 classes Q - iota(Q) in H_p/2H_p, p = 7,11,13,17,19.
# Input: prym_images_l2.out (output of prym_images.m with ELL=2, one prime per run).
import sys
rows = {}
for line in open(sys.argv[1] if len(sys.argv) > 1 else 'magma/prym_images_l2.out'):
    if line.startswith('V '):
        a = line.split(None, 3); i = int(a[2]); v = eval(a[3].replace(' ', ''))
        rows.setdefault(i, []).extend(v)
A = [rows[i][:] for i in sorted(rows)]; rk = 0
for c in range(len(A[0])):
    piv = next((r for r in range(rk, len(A)) if A[r][c] % 2), None)
    if piv is None: continue
    A[rk], A[piv] = A[piv], A[rk]
    for r in range(len(A)):
        if r != rk and A[r][c] % 2: A[r] = [(x + y) % 2 for x, y in zip(A[r], A[rk])]
    rk += 1
print("joint F2 rank:", rk)
