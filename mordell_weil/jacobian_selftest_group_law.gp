\\ Self-test of lib/jacobian.gp, part 2: inverses, commutativity, and reduced (canonical) form
\\ of all sums of the 9 known points, for primes p < 400.
\\ Run: gp -q -s 2000000000 jacobian_selftest_group_law.gp. Expected: "failures: 0".
read("../lib/jacobian.gp");
pts = [[-10,125],[-5,125],[0,125],[5,125],[10,125],[15,625],[35,6875],[100/9,1975*25/243],[-31/4,5207*25/800]];
for(i=1,#pts, if(pts[i][2]^2 != subst(F,x,pts[i][1]), error("bad point ",i)));
{bad=0; forprime(p=3,400, if(p==5||p==29||p==1009, next);
  my(fp=Mod(1,p)*F, O=[Mod(1,p)*x^0, Mod(0,p)*x^0], L=List());
  for(i=1,#pts, my(X=pts[i][1],Y=pts[i][2]); if(denominator(X)%p==0, next);
    my(D=red([x-Mod(X,p), Mod(Y,p)+0*x], fp)); listput(L,D);
    if(!iszero(add(D,[D[1],-D[2]],fp)), bad++; print("inv FAIL ",p," ",i)));
  for(i=1,#L, for(j=1,#L, if(add(L[i],L[j],fp)!=add(L[j],L[i],fp), bad++; print("comm FAIL ",p))));
  for(i=1,#L, for(j=1,#L, my(S=add(L[i],L[j],fp)); if(!iszero(S) && (S[1]!=S[1]/pollead(S[1]) || poldegree(S[2])>=poldegree(S[1]) || (S[2]^2-fp)%S[1]!=0), bad++; print("canon FAIL ",p)))));
  print("failures: ", bad)}
