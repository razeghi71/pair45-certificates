\\ Shared GP code: Cantor arithmetic on the Jacobian of C: Y^2 = X^5 - 125X^3 + 2500X + 15625 over F_q,
\\ written independently of the main sieve. Mumford reps [u,v], u monic, deg v < deg u, u | f - v^2.
\\ Not run directly: read by the recheck scripts in the sibling directories.
F0 = x^5 - 125*x^3 + 2500*x + 15625;
jzero(q) = [Mod(1,q)*x^0, Mod(0,q)*x^0];
\\ Cantor composition followed by reduction
jadd(A, B, f) = {
  my(a1=A[1], b1=A[2], a2=B[1], b2=B[2], r, s, d0, h1, h2, d, c1, c2, U, V, t);
  r = gcdext(a1, a2); h1 = r[1]; h2 = r[2]; d0 = r[3];
  s = gcdext(d0, b1 + b2); c1 = s[1]; c2 = s[2]; d = s[3];
  \\ normalise gcds to monic
  t = pollead(d); d /= t; c1 /= t; c2 /= t;
  U = (a1*a2) \ (d^2);
  V = ((c1*h1*a1*b2 + c1*h2*a2*b1 + c2*(b1*b2 + f)) \ d) % U;
  while(poldegree(U) > 2, U = (f - V^2) \ U; V = (-V) % U);
  U = U / pollead(U);
  [U, V % U]
};
jneg(A) = [A[1], (-A[2]) % A[1]];
jmul(n, A, f) = {
  my(R = [A[1]^0, 0*A[2]], P = A);
  if(n < 0, n = -n; P = jneg(P));
  while(n, if(bitand(n,1), R = jadd(R, P, f)); n >>= 1; if(n, P = jadd(P, P, f)));
  R
};
jvalid(A, f) = ((f - A[2]^2) % A[1]) == 0;
\\ base divisors D_k = (X_k,125) - oo, X_k = -10,-5,0,5
jbase(q) = vector(4, k, [x - Mod([-10,-5,0,5][k], q), Mod(125, q) + 0*x]);
\\ is the class A of the form P - oo with P affine and 4Y/125+5 a square (or 0) in F_q ?
inAq(A, q) = {
  if(poldegree(A[1]) != 1, return(0));
  my(y0 = polcoef(A[2], 0)*Mod(1,q), t = 4*y0/Mod(125,q) + 5);
  issquare(t)
};
\\ hashable key of a reduced divisor over F_q
key(A) = [poldegree(A[1]), lift(polcoef(A[1],0)), lift(polcoef(A[1],1)), lift(polcoef(A[2],0)), lift(polcoef(A[2],1))];
\\ the 12 known residues W (coordinates w.r.t. D_1..D_4), equation (W) of the paper
Wv = [[1,0,0,0],[-1,0,0,0],[0,1,0,0],[0,-1,0,0],[0,0,1,0],[0,0,-1,0],[0,0,0,1],[0,0,0,-1],[1,1,1,1],[-1,-1,-1,-1],[1,0,2,2],[-1,1,1,-1]];
