\\ Paper, Section 3.5: l-saturation of <D1..D4> in J(Q) for all odd primes l <= 200, PARI only.
\\ For a good prime q with l || #J(F_q), z_i = (m/l) D_i lies in the cyclic group A_l of order l;
\\ writing z_i = c_i * g gives a functional c on F_l^4 that vanishes on vectors a with
\\ sum a_i D_i in l J(Q). Rank 4 of the stacked functionals proves l-saturation.
\\ Run (about 17 min): gp -q -s 2000000000 saturation.gp. Stored output: saturation.out.
read("../lib/jacobian.gp");
LMAX = 200;
MC = Map(); mJ(q) = {my(m); if(mapisdefined(MC,q,&m), return(m)); m = subst(hyperellcharpoly(Mod(1,q)*F), x, 1); mapput(MC,q,m); m};
{
res = [];
forprime(l = 3, LMAX,
  my(rows = [;], q = 2, used = List());
  while(matrank(rows) < 4,
    q = nextprime(q+1); if(q==5||q==29||q==1009, next);
    my(fp = Mod(1,q)*F, m = mJ(q));
    if(m % l || (m/l) % l == 0, next);
    my(O = [Mod(1,q)*x^0, Mod(0,q)*x^0]);
    my(z = vector(4, k, mul(m/l, red([x - Mod([-10,-5,0,5][k],q), Mod(125,q)+0*x], fp), fp, O)));
    my(g = 0); for(k=1,4, if(z[k] != O, g = z[k]; break)); if(g == 0, next);
    \\ discrete logs in the cyclic group <g> of order l
    my(c = vector(4), P = O, tab = Map());
    for(j = 0, l-1, mapput(tab, P, j); P = add(P, g, fp));
    for(k=1,4, c[k] = mapget(tab, z[k]));
    rows = matconcat([rows; Mod(c, l)]); listput(used, q));
  res = concat(res, [[l, Vec(used)]]); print("l=", l, " saturated, primes q = ", Vec(used)));
print("all odd l <= ", LMAX, ": <D1..D4> is l-saturated");
}
