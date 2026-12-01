\\ GP side of the arithmetic cross-check of the Rust program: prints q, a1, a2, #J(F_q) | 3D1+5D2-7D3+11D4 | 2(D1+D2)
\\ for the primes in validation_primes.txt. Run here: gp -q -s 2000000000 check_arithmetic.gp > arithmetic_gp.txt
\\ Expected: same as arithmetic_gp.out; the fields after the first '|' equal those of the Rust "val" output (arithmetic_rust.out).
read("../lib/jacobian.gp");
if(type(QS) == "t_POL", QS = eval(strsplit(readstr("validation_primes.txt")[1], " ")));
fmt(D) = {my(u=D[1], v=D[2], d=poldegree(u)); my(s = Str(d)); for(k=0,d-1, s = Str(s, " ", lift(polcoef(u,k)))); for(k=0,d-1, s = Str(s, " ", lift(polcoef(v,k)))); s};
{foreach(QS, q, my(f = Mod(1,q)*F0, D = jbase(q), cp = hyperellcharpoly(f), s, t);
  s = jzero(q); my(c=[3,5,-7,11]); for(k=1,4, s = jadd(s, jmul(c[k], D[k], f), f));
  t = jadd(D[1], D[2], f); t = jadd(t, t, f);
  if(!jvalid(s,f) || !jvalid(t,f), error("invalid"));
  print(q, " ", polcoef(cp,3), " ", polcoef(cp,2), " ", subst(cp,x,1), " | ", fmt(s), " | ", fmt(t)));}
