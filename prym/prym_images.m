// Paper, Section 9.1: images of the 12 classes Q - iota(Q) in J(D)(F_p)/ELL for each p in PRIMES.
// Stored output (ELL = 2, PRIMES = [7, 11, 13, 17, 19], one prime per run): prym_images_l2.out.
if not assigned ELL then ELL := 2; end if;
if not assigned PRIMES then PRIMES := [7]; end if;
function setup(p)
  k := GF(p);
  Kx<x> := FunctionField(k);
  R<y> := PolynomialRing(Kx);
  f := y*(y-1)*(y-2)*(y-3)*(y-4) - 5*x*(x-1)*(x-2)*(x-3);
  FF<Y> := FunctionField(f);
  return FF, Kx;
end function;
pairs := [<0,b> : b in [0..4]] cat [<1,b> : b in [0..4]] cat [<4,5>,<9,9>];
ell := ELL;
for p in PRIMES do
  t0 := Cputime();
  FF, Kx := setup(p);
  Cl, m, mm := ClassGroup(FF);
  inv := Invariants(Cl);
  h := &*[i : i in inv | i ne 0];
  function pl(a,b)
    xx := Kx.1; res := [];
    for P in Decomposition(FF, Zeros(xx - a)[1]) do
      if Degree(P) eq 1 and Evaluate(FF.1, P) eq b then Append(~res, P); end if;
    end for;
    assert #res eq 1; return res[1];
  end function;
  imgs := [ mm(1*pl(q[1] mod p, q[2] mod p) - 1*pl((3-q[1]) mod p, q[2] mod p)) : q in pairs];
  H := sub<Cl | imgs>;
  Q, q := quo<H | ell*H>;
  printf "p %o genus %o #J %o dimHmodl %o time %o\n", p, Genus(FF), Factorization(h), #Invariants(Q), Cputime(t0);
  printf "INV %o %o\n", p, Invariants(Q);
  for i in [1..#imgs] do printf "V %o %o %o\n", p, i, Eltseq(q(H!imgs[i])); end for;
end for;
