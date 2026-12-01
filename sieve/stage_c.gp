\\ Paper, Section 7 (the lattice minimum, called "Stage C" in this repository; paper Lemma 7.1 =
\\ BMSST Lemma 12.1): rigorous lower bound for the minimum m(L) of
\\ the final lattice, and the contradiction with the Baker bound.
\\ Run: gp -q -s 2000000000 stage_c.gp     (reads certificates/final_lattice.txt; another file:
\\      (echo 'LATFILE="path";'; cat stage_c.gp) | gp -q -s 2000000000; 4 lines of 4 integers,
\\      the rows are a basis of L).
\\ m(L) ≥ min_i ‖b_i*‖ for any basis (Gram–Schmidt); we apply it to an LLL-reduced basis, exactly.
default(realprecision, 100);
LATFILE = if(type(LATFILE)=="t_POL", "certificates/final_lattice.txt", LATFILE);
lines = select(s -> #s > 0, readstr(LATFILE));
if(#lines != 4, error("expected 4 lines, got ", #lines));
M = matrix(4, 4, i, j, eval(strsplit(lines[i], " ")[j]));   \\ rows = basis vectors
idx = abs(matdet(M));
print("log10 index = ", log(idx)/log(10.));
B = M~;                                 \\ columns = basis vectors
U = qflll(B);
R = B*U;                                \\ LLL-reduced basis, columns
if(abs(matdet(U)) != 1, error("LLL transform not unimodular"));
G = R~*R;
d = vector(5); d[1] = 1; for(i=1,4, d[i+1] = matdet(G[1..i,1..i]));
gs2 = vector(4, i, d[i+1]/d[i]);        \\ exact ‖b_i*‖², rationals
mn2 = vecmin(gs2);
print("‖b_1‖ = ", sqrt(G[1,1]*1.), "   (upper bound for m(L))");
print("min_i ‖b_i*‖ = ", sqrt(mn2*1.), "   (lower bound for m(L))");
\\ target from the proof of Theorem 1.1 (Section 7): m(L) > 1.0033·10^267
target2 = (10033 * 10^263)^2;
print("lower bound > 1.0033e267 : ", mn2 > target2);
\\ Lemma 7.1 (= BMSST Lemma 12.1), mu1 = -9.069, mu2 = 1.87633, mu3 = 0.39834 (paper, Section 7),
\\ Baker bound log|X| <= 7.9855e532 (paper, Section 5).
mu1 = -9.069; mu2 = 1.87633; mu3 = 0.39834;
mL = sqrt(mn2*1.);
hlow = (mu3*mL - mu2)^2 + mu1;
print("Lemma 7.1: 2 log|X| >= ", hlow, " ; Baker: 2 log|X| <= ", 2*7.9855e532);
print("contradiction: ", hlow > 2*7.9855e532);
