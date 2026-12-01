\\ Recomputes the complete Stage-A tables of allowed classes at the primes QS (own Cantor, DL, HNF) and
\\ compares them with the tables printed by the main sieve (DUMP, default main_sieve_tables_q3_823_1733.txt).
\\ Run here: (echo 'QS=[3,823,1733];'; cat recheck_stage_a_tables.gp) | gp -q -s 2000000000  -> "lattices equal=1 ; sets equal=1".
read("../lib/jacobian.gp");
read("../lib/stage_a_tables.gp");
\\ parse the main sieve's dump for comparison
DL = select(s -> #s > 0, readstr(if(type(DUMP) == "t_POL", "main_sieve_tables_q3_823_1733.txt", DUMP)));
checkq(q) = {
  my(f = Mod(1,q)*F0, D = jbase(q), m = subst(hyperellcharpoly(f), x, 1), comps = List());
  for(i=1,#LP, my(l = LP[i], e = valuation(m, l)); if(!e, next);
    my(cof = m / l^e, d = vector(4,k, jmul(cof, D[k], f)));
    if(#select(t -> poldegree(t[1]) > 0, d) == 0, next);
    my(E = genum(d, f, q), H = mathnf(concat(E[2]~, l^BM[i]*matid(4))));
    listput(comps, [l, BM[i], cof, E[1], H, E[3]]));
  \\ allowed classes
  my(acc = Map(), npts = 0, ndrop = 0);
  for(x0 = 0, q-1, my(v = subst(F0, x, Mod(x0,q)), y);
    if(!issquare(v, &y), next);
    foreach(if(y == 0, [y], [y, -y]), yy,
      if(!issquare(4*yy/Mod(125,q) + 5), next);
      npts++;
      my(P = [x - Mod(x0,q), yy + 0*x], tup = List(), ok = 1);
      for(c=1,#comps, my(cc, z = jmul(comps[c][3], P, f));
        if(!mapisdefined(comps[c][4], key(z), &cc), ok = 0; break);
        listput(tup, canon(comps[c][5], cc)));
      if(ok, mapput(acc, Vec(tup), 1), ndrop++)));
  my(myset = Set(Mat(acc)[,1]));
  \\ Rust data for q
  my(i0 = 0); for(i=1,#DL, my(w = strsplit(DL[i]," ")); if(w[1]=="Q" && eval(w[2])==q, i0 = i));
  my(hd = strsplit(DL[i0]," "), nc = eval(hd[4]), na = eval(hd[5]), latok = 1, rs = List());
  if(nc != #comps, error("comp count differs"));
  for(c=1,nc, my(w = strsplit(DL[i0+c]," "), l = eval(w[2]), Hr = matrix(4,4,r,s, eval(w[3 + 4*(r-1) + s])));
    if(l != comps[c][1] || mathnf(Hr~) != comps[c][5], latok = 0));
  for(a=1,na, my(w = strsplit(DL[i0+nc+a]," ")[2..-1], t = vector(nc, c, canon(comps[c][5], vector(4,k, eval(w[4*(c-1)+k]))))); listput(rs, t));
  my(rset = Set(rs));
  printf("q=%d #J=%d =%s  comps (l,b,#G_l): %s\n", q, m, factor(m), vector(#comps, c, [comps[c][1], comps[c][2], comps[c][6]]));
  printf("   |A_q| mine=%d rust=%d ; dropped (P not in G) %d ; #allowed classes mine=%d rust=%d ; lattices equal=%d ; sets equal=%d\n",
    npts, eval(hd[3]), ndrop, #myset, #rset, latok, myset == rset);
  \\ known points accepted
  my(wok = 1); for(j=1,#Wv, my(t = vector(#comps, c, canon(comps[c][5], Wv[j]))); if(!setsearch(myset, t), wok = 0));
  printf("   all 12 W residues accepted: %d\n", wok);
  \\ per small l: projected accepted classes / all classes
  for(c=1,#comps, if(comps[c][1] > 7, next);
    my(H = comps[c][5], tot = prod(i=1,4,H[i,i]), pr = Set(vector(#myset, s, myset[s][c])));
    printf("   l=%d: Z^4/(Lambda+l^b) has %d classes, projection of allowed set: %d classes\n", comps[c][1], tot, #pr));
};
foreach(QS, q, checkq(q));
