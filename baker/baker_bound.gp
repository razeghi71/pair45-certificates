\\ Paper, Section 5: the bound log|X| <= 7.9855e532 for integral points of C: Y^2 = F(X), from
\\ BMSST (Algebra & Number Theory 2008) Theorem 9.2 (= Theorem 3 of arXiv:0801.4459v4),
\\ via X - a = kappa*xi^2 with
\\ kappa over the 16 coset representatives of J(Q)/2J(Q): sums of D_i = (X_i,125) - oo,
\\ X_i in {-10,-5,0,5} (they generate J(Q)/2J(Q), see mordell_weil/selmer_rank.gp);
\\ kappa = prod (X_i - a) (BMSST Lemma 3.1, a = 1).
\\ Run: gp -q -s 2000000000 baker_bound.gp          (per-coset lines = Table 1 of the paper)
\\      (echo 'TABLES=1;'; cat baker_bound.gp) | gp -q -s 2000000000
\\      also prints lines KAPPA (the 16 reduced kappa, Appendix A, Table 3) and INTER
\\      (intermediate constants for three cosets, Appendix A, Table 4).
\\ Expected last line: "overall: log|X| <= 7.9855 e532".
\\ With 'NOREDUCE=1;' prefixed, kappa is not reduced (Section 5: "Without this reduction the final
\\ bound is 6.9e737"); expected last line then "overall: log|X| <= 6.8666 e737".
TABLES = if(type(TABLES) == "t_POL", 0, TABLES);
NOREDUCE = if(type(NOREDUCE) == "t_POL", 0, NOREDUCE);
\p 60
F = y^5 - 125*y^3 + 2500*y + 15625;   \\ nf variable y (lower priority than x)
bnf = bnfinit(F, 1); nf = bnf.nf;
P5 = idealprimedec(nf, 5);
gen5 = vector(5, i, nfbasistoalg(nf, bnfisprincipal(bnf, P5[i], 1)[2]));
fu = bnf.fu;
\\ reduce kappa modulo squares: remove even parts of 5-adic valuations, then minimise the height
\\ over kappa*e1^(2a)*e2^(2b)*(+-1)  (still an algebraic integer, same class in K*/K*^2)
hgt(z) = { my(v = vector(5, j, subst(lift(z), y, rts[j]))); habs(v); }
redkap(kap) = { my(z = Mod(kap, F)); if(NOREDUCE, return(z));
  for (i = 1, 5, z = z / gen5[i]^(2*(nfeltval(nf, z, P5[i]) \ 2)));
  my(best = z, hb = hgt(z));
  for (a = -6, 6, for (b = -6, 6, my(w = z*fu[1]^(2*a)*fu[2]^(2*b));
    if (denominator(content(nfalgtobasis(nf, w))) == 1 && hgt(w) < hb, best = w; hb = hgt(w))));
  best; }
DF = abs(poldisc(F));
rts = polroots(subst(F,y,x));
habs(v) = sum(i=1,#v, log(max(1, abs(v[i]))))/#v;
\\ E = Q(a1,a2): ramified only at 29, 1009 (the Galois closure of K ramifies only where K does)
gq = lift(subst(F, y, x)/(x - Mod(y, F)));   \\ quartic over K in x
R = rnfequation(nf, gq);
dR = nfdisc([R, [29,1009]]);
DE = 29^valuation(dR,29) * 1009^valuation(dR,1009);
print("deg E = ", poldegree(R), "   D_E = 29^", valuation(dR,29), " * 1009^", valuation(dR,1009));
\\ signature of E: r1(E) = 0 (F has one real root, so no ordered pair of distinct real roots)
print("polsturm(R) = ", polsturm(R));
hal = habs(rts);
\\ Voutier and BMSST constants
dK(d) = if (d<=2, log(2)/d, (log(log(d))/log(d))^3/4);
dKp(d) = sqrt(1 + Pi^2/dK(d)^2);
c1(d,r) = (r!)^2/(2^(r-1)*d^r);
c2(d,r) = c1(d,r)*(d/dK(d))^(r-1);
c3(d,r) = c1(d,r)*d^r/dK(d);
c4(d,r) = r*d*c3(d,r);
c5(d,r) = r^(r+1)/(2*dK(d)^(r-1));
CL(d,n) = 3*30^(n+4)*(n+1)^5.5*d^2*(1+log(d));
dLK(dL,dk) = vecmax([dL, dk*dKp(dk), 0.16*dk/dK(dk)]);
wmax(d) = { my(w=2); for(m=1, 2*d^2+2, if(d % eulerphi(m) == 0 && m > w, w = m)); if (w%2, 2*w, w); }
\\ Landau (Lemma 5.1): u real, v complex places, D_K <= Lb
landau(d, u, v, w, Lb) = { my(a = 2^(-v)*Pi^(-d/2)*sqrt(Lb), best = +oo, s, f);
  for (tt = 0, 999, s = 2 - tt/1000.;
    f = 2^(-u)*w*a^s*gamma(s/2)^u*gamma(s)^v*s^(d+1)*(s-1)^(1-d); best = min(best, f)); best; }
Xs = [-10,-5,0,5];
bound(c, dkk) = {
  my(k = vecsum(c), kap = redkap(prod(i=1,4, (Xs[i] - y)^c[i])));
  my(hk = if (k==0, 0, hgt(kap)));
  my(Nk = abs(norm(kap)));
  if (TABLES,
    if (dkk == 20, printf("KAPPA c=%s kappa=%s N=%s h=%.5f\n", c, lift(kap), Nk, hk)),
    if (k > 0, print("   kappa = ", lift(kap), "   N = ", factor(Nk), "   h = ", hk)));
  my(d = dkk, u = 0, v = d/2, r = v - 1, dL = if (k==0, 60, 240));
  my(Lb = if (d == 20, DE, DE^2 * 4^20 * Nk^8));
  my(Rb = landau(d, u, v, wmax(d), Lb));
  my(N = (Nk^4 * DF)^2);  \\ N is squared, as in BMSST Theorem 9.2
  my(Hs = c5(d,r)*Rb + log(N)/d + hk);
  my(A1 = 2*Hs*CL(dL, 2*r+1)*c1(d,r)^2*dLK(dL,dL)*dLK(dL,d)^(2*r)*Rb^2);
  my(A2 = 2*Hs + A1 + A1*log((2*r+1)*max(c4(d,r),1)));
  my(B = 8*A1*log(4*A1) + 8*A2 + Hs + 20*log(2) + 13*hk + 19*hal);
  if (TABLES && (c == [0,0,0,1] || c == [0,0,0,0] || c == [0,0,1,1]),
    printf("INTER c=%s d=%d r=%d dL=%d w=%d Lb=%.4e c1=%.4e c2=%.4e c3=%.4e c4=%.4e c5=%.4e R=%.5e logN=%.4f hk=%.5f Hs=%.5e CL=%.4e dLL=%.5f dLK=%.5f A1=%.5e A2=%.5e B=%.5e hal=%.5f\n", c, d, r, dL, wmax(d), Lb, c1(d,r), c2(d,r), c3(d,r), c4(d,r), c5(d,r), Rb, log(N), hk, Hs, CL(dL,2*r+1), dLK(dL,dL), dLK(dL,d), A1, A2, B, hal));
  [k, d, r, Rb, B];
}
worst = 0;
{forvec(c = vector(4, i, [0,1]),
  my(ds = if (vecsum(c)==0, [20], [20, 40]), res = vector(#ds, j, bound(c, ds[j])));
  my(Bm = vecmax(vector(#res, j, res[j][5])));
  printf("c=%s  k=%d  R<=%s (d=%d)  log|X| <= %.3e\n", c, res[1][1], res[#res][4], res[#res][2], Bm);
  worst = max(worst, Bm))};
printf("overall: log|X| <= %.4e\n", worst);
