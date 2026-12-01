\\ Rechecks the 33 logged Stage-A rejections (sieve/logs/stage_a_rejections_sample.txt) with own tables at each prime.
\\ Run here: gp -q -s 2000000000 recheck_stage_a_rejections.gp   (prefix 'SPQ=[...];' to restrict the primes)
\\ Expected: 33 lines, each ending "(=> rejection valid)" (stored: recheck_stage_a_rejections.out).
read("../lib/jacobian.gp");
read("../lib/stage_a_tables.gp");

tables(q) = {
  my(f = Mod(1,q)*F0, D = jbase(q), m = subst(hyperellcharpoly(f), x, 1), comps = List());
  for(i=1,#LP, my(l = LP[i], e = valuation(m, l)); if(!e, next);
    my(cof = m / l^e, d = vector(4,k, jmul(cof, D[k], f)));
    if(#select(t -> poldegree(t[1]) > 0, d) == 0, next);
    my(E = genum(d, f, q), H = mathnf(concat(E[2]~, l^BM[i]*matid(4))));
    listput(comps, [l, BM[i], cof, E[1], H, E[3]]));
  my(acc = Map());
  for(x0 = 0, q-1, my(v = subst(F0, x, Mod(x0,q)), y);
    if(!issquare(v, &y), next);
    foreach(if(y == 0, [y], [y, -y]), yy,
      if(!issquare(4*yy/Mod(125,q) + 5), next);
      my(P = [x - Mod(x0,q), yy + 0*x], tup = List(), ok = 1);
      for(c=1,#comps, my(cc, z = jmul(comps[c][3], P, f));
        if(!mapisdefined(comps[c][4], key(z), &cc), ok = 0; break);
        listput(tup, cc));
      if(ok, mapput(acc, Vec(tup), 1))));
  [comps, Mat(acc)[,1]]
};
SP = select(s -> #s > 0, readstr("../../../sieve/logs/stage_a_rejections_sample.txt"));
if(type(SPQ) == "t_POL", SPQ = Set(apply(s -> eval(strsplit(s, " ")[1]), SP)));
{foreach(SPQ, q, my(T = tables(q), comps = T[1], acc = T[2], n = 0);
  for(i=1,#SP, my(w = strsplit(SP[i]," ")); if(eval(w[1]) != q, next);
    my(cl = strsplit(w[2], ","), a = vector(4,k,eval(w[2+k])), idx = List(), Hs = List());
    foreach(cl, s, my(lb = strsplit(s,":"), l = eval(lb[1]), b = eval(lb[2]), c0 = 0);
      for(c=1,#comps, if(comps[c][1]==l, c0 = c)); if(!c0, error("comp missing"));
      listput(idx, c0); listput(Hs, mathnf(concat(comps[c0][5], l^b*matid(4)))));
    my(proj = Set(vector(#acc, s, vector(#idx, j, canon(Hs[j], acc[s][idx[j]])))));
    my(ta = vector(#idx, j, canon(Hs[j], a)));
    n++; printf("q=%d comps=%s : a-class in allowed projection? %d  (=> rejection %s)\n", q, w[2], setsearch(proj, ta) > 0, if(setsearch(proj,ta),"FALSE","valid"))));}
