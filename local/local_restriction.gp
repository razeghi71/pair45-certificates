\\ Paper, Section 4: local (p-adic) restrictions on the coset kappa = [X - T] of an integral point of the
\\ genus-6 curve D: 5x(x-1)(x-2)(x-3) = y(y-1)(y-2)(y-3)(y-4), X = 5(y-2), Y = 125(x^2-3x+1).
F = t^5 - 125*t^3 + 2500*t + 15625;
nf = nfinit(F);
bid8 = idealstar(nf, 8, 1);
evenidx = select(c -> c%2==0, bid8.cyc, 1);
loc2(a) = { my(A = lift(a), D = denominator(content(A)), v);
  A = A*D^2; v = valuation(content(A), 2); A = A/2^v;
  my(l = ideallog(nf, Mod(A, F), bid8)); concat([v%2], vector(#evenidx, j, l[evenidx[j]] % 2)); }
locodd(p, a) = { my(res = []);
  foreach(idealprimedec(nf, p), pr,
    my(v = nfeltval(nf, a, pr), pi = if(pr.e==1, p, nfbasistoalg(nf, pr.gen[2])));
    res = concat(res, [v%2, 1 - nfislocalpower(nf, pr, a*pi^(v%2), 2)])); res; }
locp(p, a) = if (p==2, loc2(a), locodd(p, a));
Xs = [-10,-5,0,5];
kap = vector(16, i, my(c = binary(i-1 + 16)[2..5]); [c, Mod(prod(j=1,4,(Xs[j]-t)^c[j]), F)]);
lhs(x) = 5*x*(x-1)*(x-2)*(x-3);
rhsp(Y) = Y*(Y-1)*(Y-2)*(Y-3)*(Y-4);
dlhs(x) = 5*(4*x^3 - 18*x^2 + 22*x - 6);
drhs(Y) = 5*Y^4 - 40*Y^3 + 105*Y^2 - 100*Y + 24;
PRD(p) = idealprimedec(nf, p);
\\ is the class of X - T constant on X0 + 5p^k Z_p ?
determined(p, X0, k) = { if (p == 2, return(k >= 3));
  my(w = k + (p==5));
  foreach(PRD(p), pr, if (nfeltval(nf, Mod(X0 - t, F), pr) >= pr.e*w, return(0))); 1; }
vv(z, p) = if (z == 0, +oo, valuation(z, p));
\\ rigorous set of local classes of Z_p-points of D (tree search over cells (x,y) mod p^k)
\\ returns [reachable classes (each certified by a Hensel-liftable point), unresolved flag]
locsetR(p, kmax) = { my(R = Map(), unres = 0, cells = List());
  for (a = 0, p-1, for (b = 0, p-1, if ((lhs(a) - rhsp(b)) % p == 0, listput(cells, [a, b, 1]))));
  while (#cells,
    my(c = cells[#cells], x0 = c[1], y0 = c[2], k = c[3], X0 = 5*(y0 - 2));
    listpop(cells);
    if (determined(p, X0, k),
      my(cl = locp(p, Mod(X0 - t, F)));
      if (mapisdefined(R, cl), next);
      my(E = lhs(x0) - rhsp(y0), a = vv(dlhs(x0), p), b = vv(drhs(y0), p), e = vv(E, p));
      if (E == 0 || (e >= 2*a + 1 && e - a >= k) || (e >= 2*b + 1 && e - b >= k), mapput(R, cl, 1); next));
    if (k >= kmax, unres++; next);
    for (i = 0, p-1, for (j = 0, p-1, my(x1 = x0 + i*p^k, y1 = y0 + j*p^k);
      if ((lhs(x1) - rhsp(y1)) % p^(k+1) == 0, listput(cells, [x1, y1, k+1])))));
  [Vec(R), unres]; }
alive = vector(16, i, 1);
{foreach(concat(primes([2, 60]), [1009]), p,
  my(km = if (p == 2, 12, p == 5, 8, p < 20, 5, p < 100, 3, 2));
  my(r = locsetR(p, km), Sm = Map(), cnt = 0);
  foreach(r[1], s, mapput(Sm, s, 1));
  if (r[2], print("p=", p, ": ", r[2], " unresolved cells at depth ", km, " -> p not used"); next);
  for (i = 1, 16, if (alive[i] && !mapisdefined(Sm, locp(p, kap[i][2])), alive[i] = 0; cnt++));
  print("p=", p, ": #reachable local classes ", #r[1], ", killed ", cnt, "; alive ", vecsum(alive)));
}
print("surviving cosets c (kappa = prod (X_i - T)^c_i): ");
for (i = 1, 16, if (alive[i], print("  ", kap[i][1])));
