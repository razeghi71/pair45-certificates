\\ Paper, Section 3.1: J(Q)_tors = 0, since gcd of #J(F_p) over good primes 3 <= p <= 199 is 1.
\\ Run: gp -q torsion.gp. Expected: #J(F_7) = 107, #J(F_11) = 178, last line "... = 1".
f = x^5-125*x^3+2500*x+15625;
g = 0; forprime(p=3, 200, if(p==5||p==29, next); n = subst(hyperellcharpoly(Mod(1,p)*f), x, 1); g = gcd(g, n); print1(p,":",n," "));
print(); print("torsion bound gcd #J(F_p) = ", g);
