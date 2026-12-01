// Paper, Section 3.5 (Muller-Stoll erratum): conductor of C and number of components of the regular
// model at the bad primes. Expected: 8485690000 = 2^4*5^4*29^2*1009; one component at 29 and 1009.
P<x> := PolynomialRing(Rationals());
C := HyperellipticCurve(x^5 - 125*x^3 + 2500*x + 15625);
print Conductor(C);
for p in [2,5,29,1009] do
  try M := RegularModel(MinimalWeierstrassModel(C), p); printf "p=%o components %o\n", p, #Components(M); catch e printf "p=%o RegularModel failed\n", p; end try;
end for;
