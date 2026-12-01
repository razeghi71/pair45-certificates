\\ Sanity check, not used in the paper: rank J(Q) >= 3 from reductions at small primes alone.
\\ For primes p < 400 it reduces the 9 known points, and bounds dim J(F_p)[l] from below by the
\\ span of the l-torsion parts of their images (l <= 7). The best bound found is a rank bound.
\\ Run: gp -q -s 2000000000 rank_lower_bound_small_primes.gp. Expected last line: "rank lower bound: 3".
\\ The value 3 is not a contradiction: the rank is 4 (paper, Section 3.2: descent, and without
\\ descent at p = 7703, the first totally split prime; see independent/python_cantor/).
read("../lib/jacobian.gp");
pts = [[-10,125],[-5,125],[0,125],[5,125],[10,125],[15,625],[35,6875],[100/9,1975*25/243],[-31/4,5207*25/800]];
for(i=1,#pts, if(pts[i][2]^2 != subst(F,x,pts[i][1]), error("bad point ",i)));
\\ dimension of span of a list of order-l elements (brute force on small l)
spandim(L,l,f,O) = {my(B=List());
  for(i=1,#L, my(Pt=L[i], inspan=0);
    forvec(c=vector(#B,k,[0,l-1]), my(S=O); for(k=1,#B, S=add(S,mul(c[k],B[k],f,O),f)); if(S==Pt, inspan=1; break));
    if(!inspan, listput(B,Pt)));
  #B};
{
best = 0;
forprime(p=3, 400, if(p==5||p==29||p==1009, next);
  my(fp = Mod(1,p)*F, N = subst(hyperellcharpoly(fp), x, 1), O=[Mod(1,p)*x^0, Mod(0,p)*x^0], D=vector(#pts), ok=1);
  for(i=1,#pts, my(X=pts[i][1],Y=pts[i][2]); if(denominator(X)%p==0||denominator(Y)%p==0, ok=0; break); D[i]=red([x-Mod(X,p), Mod(Y,p)+0*x], fp));
  if(!ok, next);
  my(fa=factor(N));
  for(k=1,#fa~, my(l=fa[k,1], v=fa[k,2]); if(v<2 || l>7, next);
    my(m=N/l^v, L=List());
    for(i=1,#D, my(Q=mul(m,D[i],fp,O)); if(iszero(Q), next); my(o=ord(Q,l^v,fp,O)); listput(L, mul(o/l,Q,fp,O)));
    \\ also sums of pairs to catch more order-l elements
    for(i=1,#D, for(j=i+1,#D, my(Q=mul(m,add(D[i],D[j],fp),fp,O)); if(iszero(Q), next); my(o=ord(Q,l^v,fp,O)); listput(L, mul(o/l,Q,fp,O))));
    if(#L==0, next);
    my(r=spandim(Vec(L),l,fp,O)); if(r>=2, print("p=",p," N=",N," l=",l," dim H[l] >= ",r)); best=max(best,r)));
}
print("rank lower bound: ", max(best,1));
