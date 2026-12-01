// Paper, Section 3.5: the constants mu_2, mu_3 of BMSST Lemma 12.1 for the basis D_1..D_4.
P<x> := PolynomialRing(Rationals());
C := HyperellipticCurve(x^5 - 125*x^3 + 2500*x + 15625);
J := Jacobian(C); inf := C![1,0,0];
D := [J ! [C![X,125], inf] : X in [-10,-5,0,5]];
W := [J![C![X,s*125],inf] : X in [-10,-5,0,5,10], s in [1,-1]] cat [J![C![15,625],inf], J![C![35,6875],inf]];
print "mu2", Sqrt(Max([CanonicalHeight(w) : w in W]));
H := HeightPairingMatrix(D);
print "mu3", Sqrt(Min([e[1] : e in Eigenvalues(ChangeRing(H, RealField(30)))]));
