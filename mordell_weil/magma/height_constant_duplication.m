// Elementary bound for mu_infty (paper, Section 3.5): the duplication polynomials delta_j on the
// Kummer surface have integer coefficients, and max_j ||delta_j||_1 = 653988790876.
P<x> := PolynomialRing(Rationals());
J := Jacobian(HyperellipticCurve(x^5-125*x^3+2500*x+15625));
D := KummerSurface(J)`Delta;
print [&and[IsIntegral(c) : c in Coefficients(d)] : d in D];
print [&+[Abs(c) : c in Coefficients(d)] : d in D];
print Log(RealField(30)!653988790876)/3;
print HeightConstant(J);
print HeightConstant(J : Modified := true);
