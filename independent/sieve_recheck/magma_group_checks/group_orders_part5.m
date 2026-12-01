// #J(F_q) by Magma for the good primes q in one range (part 5 of 10 covering 3 <= q < 10^5); prints "q #J", then END.
// Run in Magma 2.29; stored output group_orders_part5.out. The "q #J" lines of all 10 parts form ../stage_a_rust/group_orders_magma.txt.
for q in [p : p in PrimesInInterval(48661,59393) | p notin {5,29,1009}] do
 P<x>:=PolynomialRing(GF(q)); N:=#Jacobian(HyperellipticCurve(x^5-125*x^3+2500*x+15625));
 printf "%o %o\n", q, N;
end for; print "END";
