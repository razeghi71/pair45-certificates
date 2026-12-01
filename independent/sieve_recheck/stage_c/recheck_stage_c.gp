\\ Rechecks Stage C: the final lattice is the last Stage-B lattice, lies in B Z^4, and its minimum (exact Gram-Schmidt
\\ and qfminim) exceeds the needed 1.0033e267. Run here: gp -q -s 2000000000 recheck_stage_c.gp
\\ Expected: every check prints 1, m(L) = 3.549...E271, "min > 1.0033e267 (exact): 1" (stored: recheck_stage_c.out).
rd(fn) = {my(L = select(s -> #s > 0, readstr(fn))); matrix(4,4,r,c, eval(strsplit(L[r]," ")[c]))};
M = rd("../../../sieve/certificates/final_lattice.txt");
T = select(s -> #s > 0, readstr("../../../sieve/certificates/stage_b_trace.txt"));
Mt = matrix(4,4,r,c, eval(strsplit(T[#T-4+r]," ")[c]));
print("final_lattice == last trace entry (same lattice): ", mathnf(M~) == mathnf(Mt~));
Bf = 2^8*3^5*5^3*7^3*11^2*13^2*17^2*19^2*23^2*29*31^2*37^2*prod(i=1,#primes([41,199]), primes([41,199])[i]);
Bt = eval(readstr("../../../sieve/certificates/B.txt")[1]);
print("B.txt == formula: ", Bt == Bf, "  digits: ", #digits(Bf), "  log10B=", log(Bf)/log(10.));
print("all entries divisible by B: ", #select(e -> e % Bf != 0, concat(Vec(M))) == 0);
idx = abs(matdet(M)); print("log10 [Z^4:L] = ", log(idx)/log(10.));
\\ L subset B Z^4 <=> M/B integral; index [B Z^4 : L]
print("[BZ^4 : L] integral: ", denominator(idx / Bf^4) == 1, "  log10 = ", log(idx/Bf^4)/log(10.));
\\ own LLL on rows -> columns
Bc = M~; U = qflll(Bc); print("U unimodular: ", abs(matdet(U)) == 1);
R = Bc*U;
\\ exact rational Gram-Schmidt by explicit projections (not via minors)
bs = vector(4); n2 = vector(4);
{for(i=1,4, my(v = R[,i]); for(j=1,i-1, v -= (R[,i]~*bs[j]) / n2[j] * bs[j]); bs[i] = v; n2[i] = v~*v);}
\\ cross-check against Gram determinants
G = R~*R; dd = vector(5,i, if(i==1,1, matdet(G[1..i-1,1..i-1])));
print("GS^2 equals Gram-det ratios: ", vector(4,i,dd[i+1]/dd[i]) == n2);
print("GS^2 product == det^2: ", prod(j=1,4,n2[j]) == idx^2);
mn2 = vecmin(n2);
default(realprecision, 60);
print("||b_i*|| = ", apply(t -> sqrt(t*1.), n2));
print("||b_1|| (LLL) = ", sqrt(G[1,1]*1.));
print("min ||b_i*|| = ", sqrt(mn2*1.));
print("min > 1.0033e267 (exact): ", mn2 > (10033*10^263)^2);
\\ also with the unreduced HNF basis (any basis gives a valid lower bound)
Bh = mathnf(M~); bs2 = vector(4); n22 = vector(4);
{for(i=1,4, my(v = Bh[,i]); for(j=1,i-1, v -= (Bh[,i]~*bs2[j]) / n22[j] * bs2[j]); bs2[i] = v; n22[i] = v~*v);}
print("HNF-basis min ||b_i*|| = ", sqrt(vecmin(n22)*1.));
\\ upper-bound sanity: shortest vector via qfminim on scaled Gram (exact enumeration of the min)
Gs = G / gcd(concat(Vec(G))); print("gcd scale ok");
r = qfminim(Gs, , 1, 2); print("qfminim min (scaled) -> m(L) = ", sqrt(r[2]*gcd(concat(Vec(G)))*1.));
\\ Lemma 7.1 (= BMSST Lemma 12.1) arithmetic, mu values as in the paper (Section 7)
mu1 = -9.069; mu2 = 1.87633; mu3 = 0.39834; mL = sqrt(mn2*1.);
print("(mu3 m - mu2)^2 + mu1 = ", (mu3*mL-mu2)^2+mu1, "   2*Baker = ", 2*7.9855e532);
print("needed m(L) > ", (sqrt(2*7.9855e532 - mu1) + mu2)/mu3);
