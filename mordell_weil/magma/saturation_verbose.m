// Paper, Section 3.5: saturation step of MordellWeilGroupGenus2 with verbose output (height bound, search region).
P<x> := PolynomialRing(Rationals());
C := HyperellipticCurve(x^5 - 125*x^3 + 2500*x + 15625);
J := Jacobian(C);
SetVerbose("MordellWeilGroup", 1);
G, mp, fl1, fl2 := MordellWeilGroupGenus2(J);
print G, fl1, fl2;
