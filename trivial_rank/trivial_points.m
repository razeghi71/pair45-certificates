// Trivial-point classes of D_{k,l}: binom(x,k) = binom(y,l), reduced mod p, in Cl^0.
// Placeholders: KK, LL, PRIMES, MODE.
//  MODE "D"  : curve D itself. Prints  V p A i vec  for P_i - P_0, and  V p <inv> i vec  for
//              P_i - inv(P_i), inv in {s, t, st} (s: x->k-1-x, t: y->l-1-y), when defined.
//  MODE "s" / "t" / "st": quotient D/<inv>; prints  V p A i vec  for pi(P_i) - pi(P_0).
// Points: Z = zeros {0..k-1}x{0..l-1}, then T = value +-1 and mirror points (value +-C(k+l,k)).
k := KK; l := LL; mode := MODE;
Q := Rationals();
bk := func<z, k | &*[Q | z - i : i in [0..k-1]] / Factorial(k)>;
Z := [<a,b> : a in [0..k-1], b in [0..l-1]];
T := [<a,b> : a in [k, -1, k+l, -l-1], b in [l, -1, k+l, -k-1] | bk(a,k) eq bk(b,l)];
pts := Z cat T;
printf "PTS %o nZ %o\n", pts, #Z;
invs := [];
if k mod 2 eq 0 then Append(~invs, <"s", func<q | <k-1-q[1], q[2]> >>); end if;
if l mod 2 eq 0 then Append(~invs, <"t", func<q | <q[1], l-1-q[2]> >>); end if;
if (k - l) mod 2 eq 0 then Append(~invs, <"st", func<q | <k-1-q[1], l-1-q[2]> >>); end if;
// Phi_k(U) with binom(x,k) = Phi_k(u^2) (k even) or u*Phi_k(u^2) (k odd), u = x-(k-1)/2.
function Phi(R, k)
  U := R.1;
  if k mod 2 eq 0 then return &*[R | U - ((2*j+1)/2)^2 : j in [0..k div 2 - 1]] / Factorial(k);
  else return &*[R | U - j^2 : j in [1..(k-1) div 2]] / Factorial(k); end if;
end function;
for p in PRIMES do
  t0 := Cputime();
  F := GF(p); Kx<x> := FunctionField(F); R<y> := PolynomialRing(Kx);
  RU<UU> := PolynomialRing(Q);
  if mode eq "D" then
    f := &*[y - i : i in [0..l-1]] - (Factorial(l) div Factorial(k)) * &*[x - i : i in [0..k-1]];
  elif mode eq "s" then  // coordinates (U, y): Phi_k(U) = binom(y,l)
    PhK := Phi(RU, k);
    f := &*[y - i : i in [0..l-1]] - Factorial(l) * Evaluate(ChangeRing(PhK, F), x);
  elif mode eq "t" then  // coordinates (V, x): binom(x,k) = Phi_l(V), generator over F(V)
    PhL := Phi(RU, l);
    f := &*[y - i : i in [0..k-1]] - Factorial(k) * Evaluate(ChangeRing(PhL, F), x);
  elif mode eq "st" then  // coordinates (V, w), w = u/v: w^e Phi_k(w^2 V) = Phi_l(V), e = k mod 2
    PhK := Phi(RU, k); PhL := Phi(RU, l);
    // as polynomial in w over F(V): w^e * Phi_k(w^2 V) - Phi_l(V)
    cK := Coefficients(PhK); // Phi_k(W) = sum cK[i+1] W^i
    f := &+[R | (F!cK[i+1]) * x^i * y^(2*i + (k mod 2)) : i in [0..#cK-1]]
         - Evaluate(ChangeRing(PhL, F), x);
    f := f / LeadingCoefficient(f);
  end if;
  FF := FunctionField(f);
  g := Genus(FF);
  Cl, m, mm := ClassGroup(FF);
  X := Kx.1; Yf := FF.1;
  // functions on FF and the values determining the image of q = <x0, y0>
  function data(q)
    u0 := Q!q[1] - (k-1)/2; v0 := Q!q[2] - (l-1)/2;
    if mode eq "D" then return [<FF!X, F!q[1]>, <Yf, F!q[2]>];
    elif mode eq "s" then return [<FF!X, F!(u0^2)>, <Yf, F!q[2]>];
    elif mode eq "t" then return [<FF!X, F!(v0^2)>, <Yf, F!q[1]>];
    else return [<FF!X, F!(v0^2)>, <Yf^2*X, F!(u0^2)>, <Yf*X, F!(u0*v0)>]; end if;
  end function;
  function pl(q)
    d := data(q);
    cand := Zeros(d[1][1] - d[1][2]);
    res := [P : P in cand | Degree(P) eq 1 and
            forall{e : e in d | Valuation(e[1], P) ge 0 and Evaluate(e[1], P) eq e[2]}];
    assert #res eq 1; return res[1];
  end function;
  P0 := pl(pts[1]);
  pls := [pl(q) : q in pts];
  printf "P %o g %o inv %o h %o\n", p, g, Invariants(Cl), ClassNumber(FF);
  for i in [1..#pts] do printf "V %o A %o %o\n", p, i, Eltseq(mm(pls[i] - P0)); end for;
  if mode eq "D" then
    for iv in invs do
      for i in [1..#pts] do
        printf "V %o %o %o %o\n", p, iv[1], i, Eltseq(mm(pls[i] - pl(iv[2](pts[i]))));
      end for;
    end for;
  end if;
  printf "time %o\n", Cputime(t0);
end for;
