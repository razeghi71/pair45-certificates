\\ Self-test of lib/jacobian.gp, part 1: for the 9 known points and primes p < 400,
\\ #J(F_p)*D = 0 (with #J(F_p) from hyperellcharpoly), D + D = 2D, and associativity.
\\ Run: gp -q -s 2000000000 jacobian_selftest_orders.gp. Expected: "failures: 0".
read("../lib/jacobian.gp");
pts = [[-10,125],[-5,125],[0,125],[5,125],[10,125],[15,625],[35,6875],[100/9,1975*25/243],[-31/4,5207*25/800]];
for(i=1,#pts, if(pts[i][2]^2 != subst(F,x,pts[i][1]), error("bad point ",i)));
{bad=0; forprime(p=3,400, if(p==5||p==29||p==1009, next);
  my(fp=Mod(1,p)*F, N=subst(hyperellcharpoly(fp),x,1), O=[Mod(1,p)*x^0, Mod(0,p)*x^0]);
  for(i=1,#pts, my(X=pts[i][1],Y=pts[i][2]); if(denominator(X)%p==0, next);
    my(D=red([x-Mod(X,p), Mod(Y,p)+0*x], fp));
    if(!iszero(mul(N,D,fp,O)), bad++; print("FAIL p=",p," i=",i));
    my(E=add(D,D,fp), E2=mul(2,D,fp,O)); if(E!=E2, bad++);
    my(A=add(add(D,E,fp),D,fp), B=add(D,add(E,D,fp),fp)); if(A!=B, bad++)));
  print("failures: ", bad)}
