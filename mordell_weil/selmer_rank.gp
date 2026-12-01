\\ Paper, Section 3.2: dim Sel^2(J/Q) = 4, bnfcertify = 1 (class group and units without GRH),
\\ and the images of the points X = -10, -5, 0, 5 span Sel^2. Uses descent.gp.
\\ Run: gp -q -s 2000000000 selmer_rank.gp
read("descent.gp");
print("bnfcertify: ", bnfcertify(bnf));
\\ coordinates of point images x - T (x = -10,-5,0,5,15) in L(S,2) w.r.t. gens
U = bnfunits(bnf, S);
coords(a) = { lift(bnfisunit(bnf, a, U)); }
print("#U[1] = ", #U[1]);
\\ build gens' coordinates to change basis
G = Mat(vector(#gens, j, coords(gens[j])));
pts = [-10,-5,0,5,15];  \\ x=35: x-T is an S-unit times a square only up to the prime 11, skipped
P = Mat(vector(#pts, j, coords(Mod(pts[j] - t, F))));
\\ solve G*c = P mod 2
C = lift(matinverseimage(G*Mod(1,2), P*Mod(1,2))); print("G rank ", rk(G), " x ", matsize(G));
print("points in Sel: ", vector(#pts, j, #select(z->z, lift(Big*Mod(1,2)*C[,j])) == 0));
print("rank of 4 points X=-10,-5,0,5 in Sel: ", rk(C[,1..4]), "  all five: ", rk(C));
