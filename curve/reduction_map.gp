\\ Paper, Section 2 (Proposition 2.1 and what follows): the map from the genus-6 curve
\\ D: C(x,4) = C(y,5) to C: Y^2 = F(X), F = X^5 - 125X^3 + 2500X + 15625, given by
\\ X = 5(y-2), Y = 125(x^2 - 3x + 1). Checks the polynomial identity (first line must be 0),
\\ Gal(F) = S_5 (order 120), the branch points disc(16F - 625^2), and lists the rational points
\\ of C with numerator <= 10^6 and denominator <= 10^3 (18 affine points).
\\ Run: gp -q reduction_map.gp
F = x^5-125*x^3+2500*x+15625;
{print(subst(F,x,5*(y-2)) - (125*(x^2-3*x+1))^2
  + 3125*(5*x*(x-1)*(x-2)*(x-3) - y*(y-1)*(y-2)*(y-3)*(y-4)))};
print(polgalois(F));
print(factor(poldisc(16*F-625^2)));
print(hyperellratpoints(F, [10^6, 10^3]));
