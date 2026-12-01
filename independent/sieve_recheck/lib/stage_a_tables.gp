\\ Shared GP code for the Stage-A table rechecks: own discrete-log enumeration and own HNF.
\\ Not run directly: read (after jacobian.gp) by ../stage_a_tables/*.gp.
LP = primes([2,199]);
\\ maximal level b_l for each l in LP (the exponents of B used by Stage A)
BM = [30,19,13,11,8,8,7,7,6,6,6,5,5,5,5,5,5,5,5,5,5,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4];
\\ canonical representative of v modulo the row lattice with upper-triangular HNF H
canon(H, v) = {v = v~; forstep(i=4,1,-1, v -= (v[i] \ H[i,i]) * H[,i]); v~};
\\ enumerate <g_1..g_4>, returning [Map key->coeffs, relation matrix (rows), group order]
genum(g, f, q) = {
  my(Hm = Map(), HL = List(), z = jzero(q), rel = vector(4));
  mapput(Hm, key(z), [0,0,0,0]); listput(HL, [z,[0,0,0,0]]);
  for(j=1,4, my(base = Vec(HL), cur = g[j], k = 1, c);
    while(1,
      if(mapisdefined(Hm, key(cur), &c), rel[j] = k*vector(4,t,t==j) - c; break);
      for(s=1,#base, my(nd = jadd(base[s][1], cur, f), cc = base[s][2] + k*vector(4,t,t==j));
        mapput(Hm, key(nd), cc); listput(HL, [nd, cc]));
      cur = jadd(cur, g[j], f); k++));
  [Hm, matrix(4,4,r,c,rel[r][c]), #HL]
};
