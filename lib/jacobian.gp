\\ Cantor arithmetic on the Jacobian of C: Y^2 = F(X), F = X^5 - 125X^3 + 2500X + 15625.
\\ A divisor class is a reduced Mumford pair [u, v] (u monic, deg v < deg u <= 2, u | v^2 - f).
\\ The zero class over F_p is O = [Mod(1,p)*x^0, Mod(0,p)*x^0]. Used by the gp scripts in
\\ mordell_weil/; read it with read("../lib/jacobian.gp").

F = x^5-125*x^3+2500*x+15625;

\\ reduction of a Mumford pair
red(D,f) = {my(u=D[1],v=D[2]); v = v % u;
  while(poldegree(u)>2, u = (f - v^2)/u; v = (-v) % u);
  u = u/pollead(u); [u, v % u]};

\\ composition (Cantor's algorithm) followed by reduction
add(D1,D2,f) = {my(u1=D1[1],v1=D1[2],u2=D2[1],v2=D2[2],g1,g2,d0,d,u,v);
  g1 = gcdext(u1,u2); d0=g1[3];
  g2 = gcdext(d0, v1+v2); d=g2[3];
  u = u1*u2/d^2;
  v = ((g2[1]*g1[1]*u1*v2 + g2[1]*g1[2]*u2*v1 + g2[2]*(v1*v2+f))/d) % u;
  red([u,v],f)};

\\ n*D by double-and-add
mul(n,D,f,O) = {my(acc=O, Q=D); while(n>0, if(n%2, acc=add(acc,Q,f)); n\=2; if(n, Q=add(Q,Q,f))); acc};

iszero(D) = poldegree(D[1])==0;

\\ order of D, given that N*D = 0
ord(D,N,f,O) = {my(n=N, fa=factor(N)); for(i=1,#fa~, my(l=fa[i,1]); for(j=1,fa[i,2], if(iszero(mul(n/l,D,f,O)), n/=l, break))); n};
