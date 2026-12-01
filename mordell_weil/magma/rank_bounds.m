// Paper, Sections 3.2 and 3.5: RankBounds(J) = 4 4 and HeightConstant(J).
P<x> := PolynomialRing(Rationals());
C := HyperellipticCurve(x^5 - 125*x^3 + 2500*x + 15625);
J := Jacobian(C);
print RankBounds(J);
print HeightConstant(J);
