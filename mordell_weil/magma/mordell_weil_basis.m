// Paper, Section 3.3: Mordell-Weil basis (MordellWeilGroupGenus2), regulator, coordinates of the known points in D_1..D_4.
P<x> := PolynomialRing(Rationals());
C := HyperellipticCurve(x^5 - 125*x^3 + 2500*x + 15625);
J := Jacobian(C);
inf := C![1,0,0];
G, mp, fl1, fl2 := MordellWeilGroupGenus2(J);
B := [mp(g) : g in OrderedGenerators(G)];
pts := [J ! [C![X,125], inf] : X in [-10,-5,0,5,10]] cat [J![C![15,625],inf], J![C![35,6875],inf]];
H := HeightPairingMatrix(B);
print "basis det", Determinant(H);
for D in pts do
  M := HeightPairingMatrix(B cat [D]);
  v := Solution(H, Vector([M[i,5] : i in [1..4]]));
  print D, [Round(v[i]) : i in [1..4]], [v[i] - Round(v[i]) : i in [1..4]];
end for;
c1, c2 := HeightConstant(J);
print "HeightConstant", c1, c2;
print "naive/canonical heights of basis", [Height(b) : b in B], [CanonicalHeight(b) : b in B];
print "eigenvalues", [Sqrt(e[1]) : e in Eigenvalues(ChangeRing(H, RealField(30)))];
