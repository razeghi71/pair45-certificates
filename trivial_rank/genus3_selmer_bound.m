// Genus-3 hyperelliptic cases (CASES: <k, c, W(q)>): D(2,7): W^2 = 1 + 8 binom(y,7), D(4,7)/s: W^2 = 1 + 24 binom(y,7).
// 2-Selmer rank bound (TwoSelmerGroup) and, if available, rank of the trivial span via heights.
SetClassGroupBounds("GRH");
Q := Rationals(); P<t> := PolynomialRing(Q);
bk := func<z, k | &*[Q | z - i : i in [0..k-1]] / Factorial(k)>;
bp := func<k | &*[P | t - i : i in [0..k-1]] / Factorial(k)>;
function Tpts(k, l)
  Z := [<a,b> : a in [0..k-1], b in [0..l-1]];
  T := [<a,b> : a in [k, -1, k+l, -l-1], b in [l, -1, k+l, -k-1] | bk(a,k) eq bk(b,l)];
  return Z, T;
end function;
for c in [CASES] do
  Z, T := Tpts(c[1], 7);
  C0 := HyperellipticCurve(1 + c[2]*bp(7)); C, phi := IntegralModel(C0); J := Jacobian(C);
  pts := [phi(C0 ! [q[2], c[3](q), 1]) : q in Z cat T];
  printf "k=%o: genus %o, |T| = %o\n", c[1], Genus(C), #T;
  t0 := Cputime();
  rb := RankBound(J);
  printf "  RankBound (2-Selmer) = %o  (time %o)\n", rb, Cputime(t0);
  D := [J ! (p - pts[1]) : p in pts];
  try
    printf "  rank<Z> = %o, rank<all> = %o\n", #ReducedBasis(D[1..#Z]), #ReducedBasis(D);
  catch e
    printf "  heights unavailable: %o\n", e`Object;
  end try;
end for;
