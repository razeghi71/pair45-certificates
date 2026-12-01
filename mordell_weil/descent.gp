\\ Library for selmer_rank.gp (Paper, Section 3.2); not meant to be run on its own.
\\ Schaefer 2-descent for J(C), C: Y^2 = F(X), F = X^5-125X^3+2500X+15625 (odd degree, monic).
\\ Sel^2(J/Q) = { a in L(S,2) : N(a) in Q*^2, res_p(a) in Im(J(Q_p)/2) for p in S u {oo} }.
F = t^5 - 125*t^3 + 2500*t + 15625;
Fx(x) = x^5 - 125*x^3 + 2500*x + 15625;
bnf = bnfinit(F, 1);
nf = bnf.nf;
SP = [2,5,29,1009];
PR = vector(#SP, i, idealprimedec(nf, SP[i]));
bid8 = idealstar(nf, 8, 1);
evenidx = select(c -> c%2==0, bid8.cyc, 1);
\\ local class at p: vector over F_2
loc2(a) = {
  my(A = lift(a), D = denominator(content(A)), v);
  A = A*D^2; \\ same square class, now in Z[t] (Z[t] is 2-maximal: index 5^20)
  v = valuation(content(A), 2); A = A/2^v;
  my(l = ideallog(nf, Mod(A, F), bid8));
  concat([v%2], vector(#evenidx, j, l[evenidx[j]] % 2));
}
locodd(i, a) = {
  my(p = SP[i], res = []);
  foreach(PR[i], pr,
    my(v = nfeltval(nf, a, pr), pi = if(pr.e==1, p, nfbasistoalg(nf, pr.gen[2])));
    if (nfeltval(nf, pi, pr) != 1, error("uniformizer"));
    res = concat(res, [v%2, 1 - nfislocalpower(nf, pr, a*pi^(v%2), 2)]));
  res;
}
locvec(i, a) = if (SP[i]==2, loc2(a), locodd(i, a));
locinf(a) = [nfeltsign(nf, a, 1) < 0];
normvec(a) = { my(n = norm(Mod(lift(a),F))); concat([n<0], vector(#SP, j, valuation(n, SP[j]) % 2)); }
\\ F_2 linear algebra helpers
rk(M) = matrank(M*Mod(1,2));
\\ is F(x) a square in Q_p (x rational, F(x) != 0)
issqp(z, p) = { my(v = valuation(z,p), u); if (v%2, return(0)); u = z/p^v; u = numerator(u)*denominator(u);
  if (p==2, u%8==1, kronecker(u, p)==1); }
\\ local image at p from random points of C(Q_p) (x in Q, p-adically random)
dimJ2(p) = #factorpadic(Fx('x), p, 30)[,1] - 1;
locimage(i, ntries) = {
  my(p = SP[i], W = [;], target = dimJ2(p) + (p==2)*2, x, z, w);
  for (n = 1, ntries,
    x = random(2*10^6) - 10^6; x = x * p^(random(9)-4) / (1 + random(50));
    z = Fx(x); if (z == 0 || !issqp(z, p), next);
    w = Col(locvec(i, Mod(x - t, F)));
    if (rk(matconcat([W, w])) > rk(W), W = matconcat([W, w]));
    if (rk(W) == target, break));
  [W, target];
}
\\ quotient map with kernel W (rows annihilating W)
quot(W, n) = if (#W == 0, matid(n), lift(matker(Mat(W~)*Mod(1,2))~));
S = concat(PR);
print("#S primes = ", #S, "   clgp = ", bnf.clgp.cyc);
su = bnfsunit(bnf, S);
gens = concat([[nfbasistoalg(nf, bnf.tu[2])], bnf.fu, su[1]]);
gens = apply(g -> Mod(lift(nfbasistoalg(nf, g)), F), gens);
print("dim L(S,2) generators: ", #gens, "   S-class group: ", su[5].cyc);
\\ build matrix
rows = [];
Nmat = Mat(vector(#gens, j, Col(normvec(gens[j]))));
print("rank of norm map on L(S,2): ", rk(Nmat));
Big = Nmat;
{for (i = 1, #SP,
  my(r = locimage(i, 20000), W = r[1], tg = r[2]);
  my(n = #locvec(i, gens[1]));
  print("p=", SP[i], ": local space dim ", n, ", image dim found ", rk(W), " (expected ", tg, ")");
  my(Q = quot(W, n), Mi = Mat(vector(#gens, j, Col(locvec(i, gens[j])))));
  Big = matconcat([Big; Q*Mi]))};
Minf = Mat(vector(#gens, j, Col(locinf(gens[j]))));
print("real place: J(R)/2 = 0 since F has ", polsturm(F), " real root(s); impose positivity");
Big = matconcat([Big; Minf]);
K = matker(Big*Mod(1,2));
print("dim Sel^2(J/Q) = ", #K);
