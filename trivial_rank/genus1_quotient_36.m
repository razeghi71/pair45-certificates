// D(3,6)/tau : binom(x,3) = Phi_6(V), a plane cubic in (x, V). Exact rank of trivial span.
Q := Rationals(); A2<X,V> := AffineSpace(Q, 2);
bk := func<z, k | &*[Q | z - i : i in [0..k-1]] / Factorial(k)>;
Phi6 := (V - 1/4)*(V - 9/4)*(V - 25/4)/720;
C := Curve(A2, X*(X-1)*(X-2)/6 - Phi6);
printf "genus %o\n", Genus(C);
k := 3; l := 6;
Z := [<a,b> : a in [0..k-1], b in [0..l-1]];
T := [<a,b> : a in [k, -1, k+l, -l-1], b in [l, -1, k+l, -k-1] | bk(a,k) eq bk(b,l)];
A := Z cat T;
Cp := ProjectiveClosure(C);
pts := [Cp ! [q[1], (q[2]-5/2)^2, 1] : q in A];
E, phi := EllipticCurve(Cp, pts[1]);
Ep := [phi(p) : p in pts];
r1, r2 := RankBounds(E);
printf "D(3,6)/t: E = %o, cond %o, tors %o\n   rank<Z> = %o, rank<all trivial> = %o, MW rank bounds %o %o\n",
  aInvariants(MinimalModel(E)), Conductor(E), Invariants(TorsionSubgroup(E)),
  #ReducedBasis(Ep[1..#Z]), #ReducedBasis(Ep), r1, r2;
