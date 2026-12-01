\\ Reference values for `mwsieve validate`: #J(F_p) via hyperellcharpoly, and Cantor arithmetic
\\ (the code of lib/jacobian.gp, here with signed multiples; self-contained) for 3D1+5D2-7D3+11D4
\\ and 2(D1+D2), at the primes in validation/primes.txt.
\\ Run: gp -q -s 2000000000 validate_against_gp.gp; output must equal validation/gp_output.txt.
\\ `mwsieve validate $(cat validation/primes.txt)` (validation/rust_output.txt) prints the same lines
\\ followed by " | bad=0 killed=true"; strip that suffix and the two files must be identical.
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
mul(n,D,f,O) = {my(acc=O, Q=D, neg=(n<0)); n=abs(n); while(n>0, if(n%2, acc=add(acc,Q,f)); n\=2; if(n, Q=add(Q,Q,f))); if(neg, acc=[acc[1], -acc[2] % acc[1]]); acc};
fmt(D) = {my(u=D[1], v=D[2], d=poldegree(u), c(P,k)=lift(polcoeff(P,k)));
  if(d==0, return("0 0 0 0 0"));
  if(d==1, return(Str("1 0 ", c(u,0), " 0 ", c(v,0))));
  Str("2 ", c(u,1), " ", c(u,0), " ", c(v,1), " ", c(v,0))};
PR = readvec("validation/primes.txt");
{
for(i=1,#PR, my(p=PR[i], fp=Mod(1,p)*F, cp=hyperellcharpoly(fp), O=[Mod(1,p)*x^0, Mod(0,p)*x^0], D, s, t);
  \\ charpoly x^4 - s1 x^3 + s2 x^2 - p s1 x + p^2; L(T) = 1 + a1 T + a2 T^2 + ...: a1 = -s1, a2 = s2
  my(a1 = polcoeff(cp,3), a2 = polcoeff(cp,2), N = subst(cp,x,1));
  D = vector(4, k, red([x - Mod([-10,-5,0,5][k],p), Mod(125,p)+0*x], fp));
  s = O; my(c=[3,5,-7,11]); for(k=1,4, s = add(s, mul(c[k], D[k], fp, O), fp));
  t = add(D[1], D[2], fp); t = add(t, t, fp);
  print(p, " ", a1, " ", a2, " ", N, " | ", fmt(s), " | ", fmt(t)));
}
