// Paper, Section 3.3: MordellWeilGroupGenus2 on J; the two flags (rank proved, saturated) must be true true.
P<x> := PolynomialRing(Rationals());
C := HyperellipticCurve(x^5 - 125*x^3 + 2500*x + 15625);
J := Jacobian(C);
pts := [J ! [C![X,125], C![1,0,0]] : X in [-10,-5,0,5]];
print pts;
print HeightPairingMatrix(pts);
print Regulator(pts);
time G, mp, fl1, fl2 := MordellWeilGroupGenus2(J);
print G, fl1, fl2;
print [mp(g) : g in OrderedGenerators(G)];
