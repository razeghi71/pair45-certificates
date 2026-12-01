\\ GP version of rank_lower_bound_split_prime.py (own Cantor code): dim of H[2] in the 2-Sylow part at p = 7703, 14699.
\\ Run: gp -q -s 2000000000 rank_lower_bound_split_prime.gp
\\ Expected: "dim H[l] >= 4" at both primes, "rank lower bound: 4" (stored: rank_lower_bound_split_prime_gp.out).
F = x^5-125*x^3+2500*x+15625;
pts = [[-10,125],[-5,125],[0,125],[5,125],[10,125],[15,625],[35,6875],[100/9,1975*25/243],[-31/4,5207*25/800]];
for(i=1,#pts, if(pts[i][2]^2 != subst(F,x,pts[i][1]), error("bad point ",i)));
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
iszero(D) = poldegree(D[1])==0;
ord(D,N,f,O) = {my(n=N, fa=factor(N)); for(i=1,#fa~, my(l=fa[i,1]); for(j=1,fa[i,2], if(iszero(mul(n/l,D,f,O)), n/=l, break))); n};
\\ dimension of span of a list of order-l elements (brute force on small l)
spandim(L,l,f,O) = {my(B=List());
  for(i=1,#L, my(Pt=L[i], inspan=0);
    forvec(c=vector(#B,k,[0,l-1]), my(S=O); for(k=1,#B, S=add(S,mul(c[k],B[k],f,O),f)); if(S==Pt, inspan=1; break));
    if(!inspan, listput(B,Pt)));
  #B};
{
best = 0;
foreach([7703,14699], p, if(p==5||p==29||p==1009, next);
  my(fp = Mod(1,p)*F, N = subst(hyperellcharpoly(fp), x, 1), O=[Mod(1,p)*x^0, Mod(0,p)*x^0], D=vector(#pts), ok=1);
  for(i=1,#pts, my(X=pts[i][1],Y=pts[i][2]); if(denominator(X)%p==0||denominator(Y)%p==0, ok=0; break); D[i]=red([x-Mod(X,p), Mod(Y,p)+0*x], fp));
  if(!ok, next);
  my(fa=factor(N));
  for(k=1,#fa~, my(l=fa[k,1], v=fa[k,2]); if(v<2 || l>2, next);
    my(m=N/l^v, L=List());
    for(i=1,#D, my(Q=mul(m,D[i],fp,O)); if(iszero(Q), next); my(o=ord(Q,l^v,fp,O)); listput(L, mul(o/l,Q,fp,O)));
    \\ also sums of pairs to catch more order-l elements
    for(i=1,#D, for(j=i+1,#D, my(Q=mul(m,add(D[i],D[j],fp),fp,O)); if(iszero(Q), next); my(o=ord(Q,l^v,fp,O)); listput(L, mul(o/l,Q,fp,O))));
    if(#L==0, next);
    my(r=spandim(Vec(L),l,fp,O)); if(r>=2, print("p=",p," N=",N," l=",l," dim H[l] >= ",r)); best=max(best,r)));
}
print("rank lower bound: ", max(best,1));
