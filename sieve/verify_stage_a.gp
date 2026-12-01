\\ Independent spot check (PARI/GP only) of Stage-A rejections.
\\ Input lines (from `mwsieve stagea ... --spot <state> --n N --qlimit Q`):
\\   "q l1:b1,l2:b2,... a1 a2 a3 a4"   meaning: the prime q rejects every a' ≡ a (mod B).
\\ Check: with gp's own Cantor arithmetic and m = #J(F_q) from hyperellcharpoly, for every
\\ P ∈ A_q (affine, 4Y/125+5 a square or 0) some listed ℓ has
\\   (m/ℓ^e)·(P − φ_q(a)) ∉ ℓ^b·G_ℓ,  G_ℓ = ⟨(m/ℓ^e)·D̃_k⟩,  ℓ^e ‖ m.
\\ This is exactly "no P ∈ A_q has φ_q-class ≡ a modulo the ℓ-parts used", proved from scratch.
\\ Self-contained (does not use lib/). Paper, Section 8. Default input:
\\ logs/stage_a_rejections_sample.txt (33 rejections). Run: gp -q -s 2000000000 verify_stage_a.gp
\\ Stored output: logs/verify_stage_a.out (33 x "rejection verified").
SPOT = if(type(SPOT)=="t_POL", "logs/stage_a_rejections_sample.txt", SPOT);
F = x^5-125*x^3+2500*x+15625;
red(D,f) = {my(u=D[1],v=D[2]); v = v % u;
  while(poldegree(u)>2, u = (f - v^2)/u; v = (-v) % u);
  u = u/pollead(u); [u, v % u]};
add(D1,D2,f) = {my(u1=D1[1],v1=D1[2],u2=D2[1],v2=D2[2],g1,g2,d0,d,u,v);
  g1 = gcdext(u1,u2); d0=g1[3];
  g2 = gcdext(d0, v1+v2); d=g2[3];
  u = u1*u2/d^2;
  v = ((g2[1]*g1[1]*u1*v2 + g2[1]*g1[2]*u2*v1 + g2[2]*(v1*v2+f))/d) % u;
  red([u,v],f)};
mul(n,D,f,O) = {my(acc=O, Q=D); while(n>0, if(n%2, acc=add(acc,Q,f)); n\=2; if(n, Q=add(Q,Q,f))); acc};
neg(D) = [D[1], (-D[2]) % D[1]];
closure(gens, f, O) = {my(M=Map(), L=List([O])); mapput(M, O, 1);
  for(j=1,#gens, my(g=gens[j], base=Vec(L), cur=base);
    while(1, cur = vector(#cur, i, add(cur[i], g, f));
      if(mapisdefined(M, cur[1]), break);
      for(i=1,#cur, mapput(M, cur[i], 1); listput(L, cur[i]))));
  M};
S = select(t -> #t > 0, readstr(SPOT));
{
for(i=1,#S, my(w = strsplit(S[i], " "), q = eval(w[1]), comps = strsplit(w[2], ","),
    a = vector(4, k, eval(w[2+k])), f = Mod(1,q)*F, O = [Mod(1,q)*x^0, Mod(0,q)*x^0]);
  my(m = subst(hyperellcharpoly(f), x, 1));
  my(Db = vector(4, k, red([x - Mod([-10,-5,0,5][k],q), Mod(125,q)+0*x], f)));
  my(Pa = O); for(k=1,4, Pa = add(Pa, mul(a[k] % m, Db[k], f, O), f));
  my(nPa = neg(Pa));
  my(CL = vector(#comps, c, my(lb = strsplit(comps[c], ":"), l = eval(lb[1]), b = eval(lb[2]),
       e = valuation(m, l), cof = m / l^e, d = vector(4, k, mul(cof, Db[k], f, O)));
       [cof, closure(vector(4, k, mul(l^b, d[k], f, O)), f, O)]));
  my(npts = 0, compat = 0);
  for(x0 = 0, q-1, my(v = subst(F, x, Mod(x0, q)));
    if(!issquare(v), next);
    my(y = sqrt(v), ys = if(y == 0, [y], [y, -y]));
    for(j = 1, #ys, my(yy = ys[j]);
      if(!issquare(4*yy/Mod(125,q) + 5), next);
      npts++;
      my(P = [x - Mod(x0,q), yy + 0*x], Dlt = add(P, nPa, f), ok = 1);
      for(c = 1, #CL, if(!mapisdefined(CL[c][2], mul(CL[c][1], Dlt, f, O)), ok = 0; break));
      if(ok, compat++)));
  if(compat, error("line ", i, " q=", q, ": ", compat, " points compatible: rejection FALSE"));
  print("line ", i, " q=", q, " comps=", w[2], " points in A_q: ", npts, "  rejection verified"));
}
print("done");
