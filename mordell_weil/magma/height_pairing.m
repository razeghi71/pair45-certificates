// Paper, Sections 3.4-3.5: height pairing matrix of D_1..D_4, its eigenvalues, and the canonical heights of the 12 points of W.
P<x> := PolynomialRing(Rationals());
C := HyperellipticCurve(x^5 - 125*x^3 + 2500*x + 15625);
J := Jacobian(C); inf := C![1,0,0];
D := [J ! [C![X,125], inf] : X in [-10,-5,0,5]];
M := HeightPairingMatrix(D);
print "M ="; print ChangeRing(M, RealField(12));
print "eig", [RealField(10)!e[1] : e in Eigenvalues(ChangeRing(M,RealField(40)))];
print "det", RealField(15)!Determinant(M);
W := [<X,s*125> : X in [-10,-5,0,5,10], s in [1,-1]] cat [<15,625>, <35,6875>];
for w in W do print w, RealField(10)!Height(J![C![w[1],w[2]],inf]), RealField(10)!Sqrt(Height(J![C![w[1],w[2]],inf])); end for;
print "naive", RealField(10)!NaiveHeight(J![C![35,6875],inf]);
// independent of saturation: check heights of multiples
print "h(5D1)/25", RealField(12)!(Height(5*D[1])/25), RealField(12)!Height(D[1]);

