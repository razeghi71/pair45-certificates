\\ Checks over Q that each of the 12 residues w in W is a class P - oo with P on C, and that 4Y/125+5 is a square.
\\ Run here: gp -q known_residues_square_condition.gp
\\ Expected: 12 lines, each "on C: 1 ... issquare=1".
read("../lib/jacobian.gp");
D = vector(4, k, [x - [-10,-5,0,5][k], 125 + 0*x]);
z = [x^0, 0*x];
{for(j=1,#Wv, my(R = z); for(k=1,4, R = jadd(R, jmul(Wv[j][k], D[k], F0), F0));
  my(X0 = -polcoef(R[1],0), Y0 = polcoef(R[2],0));
  printf("%s -> u=%s v=%s  point (X,Y)=(%s,%s)  on C: %d  t=4Y/125+5=%s issquare=%d\n", Wv[j], R[1], R[2], X0, Y0,
    Y0^2 == subst(F0,x,X0), 4*Y0/125+5, issquare(4*Y0/125+5)));}
