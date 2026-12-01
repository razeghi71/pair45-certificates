// Paper, Section 9.1: relations among the 12 classes Q - iota(Q) in J(D)(F_p) for p in PRIMES
// (they come from div(x/(x-3)) and div((x-1)/(x-2))). Stored output: prym_relations.out.
if not assigned PRIMES then PRIMES := [7, 11, 13]; end if;
function setup(p)
  k := GF(p);
  Kx<x> := FunctionField(k);
  R<y> := PolynomialRing(Kx);
  f := y*(y-1)*(y-2)*(y-3)*(y-4) - 5*x*(x-1)*(x-2)*(x-3);
  FF<Y> := FunctionField(f);
  return FF, Kx;
end function;
pairs := [<0,b> : b in [0..4]] cat [<1,b> : b in [0..4]] cat [<4,5>,<9,9>];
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
  Z12 := FreeAbelianGroup(#imgs);
  phi := hom<Z12 -> Cl | imgs>;
  Ker := Kernel(phi);
  printf "p %o genus %o #J %o time %o\n", p, Genus(FF), Factorization(h), Cputime(t0);
  for g in Generators(Ker) do printf "K %o %o\n", p, Eltseq(Z12!g); end for;
end for;
