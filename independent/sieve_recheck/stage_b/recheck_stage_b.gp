\\ Rechecks Stage-B steps (second GP implementation): from B Z^4, each logged lattice of sieve/certificates/stage_b_trace.txt.
\\ Run here: (echo 'STEPS=[1..243]; HCP=0;'; cat recheck_stage_b.gp) | gp -q -s 2000000000   (HCP=1, the default, also recomputes #J)
\\ Expected per step: "OK", #H = log = gain, bad=0, [Lb:La] = #H, lattice_match=1 (stored: recheck_stage_b_all_steps.out).
\\ (echo 'UNUSED=[223,227,257];'; cat recheck_stage_b.gp) | gp -q -s 2000000000 : the test is not vacuous
\\ (expected #H = 293, 461, 79 with bad = 15, 9, 3; stored: recheck_stage_b_unused_primes.out).
if(type(HCP) == "t_POL", HCP = 1);
read("../lib/jacobian.gp");
Bnum = eval(readstr("../../../sieve/certificates/B.txt")[1]);
T = select(s -> #s > 0, readstr("../../../sieve/certificates/stage_b_trace.txt"));
nst = #T / 5;
TQ = vector(nst, i, eval(strsplit(T[5*i-4], " ")[2]));
TG = vector(nst, i, eval(strsplit(T[5*i-4], " ")[4]));
TL = vector(nst, i, matrix(4, 4, r, c, eval(strsplit(T[5*i-4+r], " ")[c])));
\\ logged m and #H from the lines "q=... m=... #H=..." of the Stage-B log
LM = Map(); LH = Map();
{foreach(readstr("../../../sieve/logs/stage_b.log"), s, my(w = strsplit(s, " "), val = t -> eval(strsplit(t, "=")[2]));
  if(#w >= 3 && strsplit(w[1], "=")[1] == "q" && strsplit(w[2], "=")[1] == "m",
    mapput(LM, val(w[1]), val(w[2])); mapput(LH, val(w[1]), val(w[3]))));}
lincomb(c, D, f, m) = {my(R = jzero(q0)); for(k=1,4, R = jadd(R, jmul(c[k] % m, D[k], f), f)); R};
checkstep(i) = {
  my(q = TQ[i], f, D, m, Lb, La, h, Hm, HL, rel, Rm, Wt, bad, Ln, ok, mh);
  q0 = q; f = Mod(1,q)*F0; D = jbase(q);
  Lb = if(i == 1, Bnum*matid(4), TL[i-1]); La = TL[i];
  m = mapget(LM, q);
  mh = if(HCP, subst(hyperellcharpoly(f), x, 1), m);
  for(k=1,4, if(jmul(m, D[k], f) != jmul(0, D[k], f), error("m*D_k != 0 at q=", q)));
  Wt = vector(#Wv, j, lincomb(Wv[j], D, f, m));
  for(j=1,#Wt, if(!inAq(Wt[j], q), error("w not in A_q at q=", q)));
  h = vector(4, j, lincomb(Lb[j,], D, f, m));
  Hm = Map(); HL = List(); my(z = jzero(q)); mapput(Hm, key(z), 1); listput(HL, [z, [0,0,0,0]]);
  rel = vector(4);
  for(j=1,4,
    my(base = Vec(HL), cur = h[j], k = 1, e);
    while(1,
      if(mapisdefined(Hm, key(cur), &e), rel[j] = k*vector(4,t,t==j) - HL[e][2]; break);
      for(s=1,#base, my(nd = jadd(base[s][1], cur, f));
        listput(HL, [nd, base[s][2] + k*vector(4,t,t==j)]); mapput(Hm, key(nd), #HL));
      cur = jadd(cur, h[j], f); k++));
  \\ sanity: each relation really is a relation
  for(j=1,4, my(c = rel[j], R = jzero(q)); for(t=1,4, R = jadd(R, jmul(c[t], h[t], f), f));
    if(R != jzero(q) && poldegree(R[1]) != 0, error("bad relation")));
  bad = 0;
  for(s=2,#HL, for(j=1,#Wt, if(inAq(jadd(Wt[j], HL[s][1], f), q), bad++)));
  Rm = matrix(4,4,r,c,rel[r][c]);
  Ln = Rm*Lb;
  ok = (mathnf(Ln~) == mathnf(La~));
  printf("step %3d q=%5d m_log=%d m_hcp=%d %s  #H=%d (log %d, gain %d)  bad=%d  [Lb:La]=%d  lattice_match=%d\n",
    i, q, m, mh, if(m==mh,"OK","DIFF"), #HL, mapget(LH,q), TG[i], bad, abs(matdet(La))/abs(matdet(Lb)), ok);
};
\\ Non-vacuity test (paper, Section 8): at primes q not used by the run, starting from B Z^4,
\\ the hypothesis of the lemma fails (bad > 0) or H is trivial. Run with UNUSED=[223,227,257].
unusedprime(q) = {
  my(f, D, m, h, Hm, HL, Wt, bad);
  q0 = q; f = Mod(1,q)*F0; D = jbase(q); m = subst(hyperellcharpoly(f), x, 1);
  Wt = vector(#Wv, j, lincomb(Wv[j], D, f, m));
  h = vector(4, j, lincomb(Bnum*vector(4,t,t==j), D, f, m));
  Hm = Map(); HL = List(); my(z = jzero(q)); mapput(Hm, key(z), 1); listput(HL, z);
  for(j=1,4,
    my(base = Vec(HL), cur = h[j]);
    while(!mapisdefined(Hm, key(cur)),
      for(s=1,#base, my(nd = jadd(base[s], cur, f)); listput(HL, nd); mapput(Hm, key(nd), #HL));
      cur = jadd(cur, h[j], f)));
  bad = 0;
  for(s=2,#HL, for(j=1,#Wt, if(inAq(jadd(Wt[j], HL[s], f), q), bad++)));
  printf("unused q=%d  #H=%d  bad=%d\n", q, #HL, bad);
};
if(type(STEPS) != "t_POL", for(s=1,#STEPS, checkstep(STEPS[s])));
if(type(UNUSED) != "t_POL", for(s=1,#UNUSED, unusedprime(UNUSED[s])));
