\\ Paper, Sections 2-3: the quintic field K = Q(alpha), F(alpha) = 0, F = X^5-125X^3+2500X+15625.
\\ Prints disc F = 5^20 * 29^2 * 1009, the field discriminant, class group, regulator, and the
\\ splitting of the bad primes 2, 5, 29, 1009. Run: gp -q -s 2000000000 number_field.gp
F = x^5 - 125*x^3 + 2500*x + 15625;
print("irred ", polisirreducible(F), " disc ", factor(poldisc(F)));
print("real roots ", polsturm(F));
bnf = bnfinit(subst(F,x,t),1);
print("field disc ", factor(bnf.disc));
print("index [O_K:Z[T]] ", factor(sqrtint(poldisc(F)/bnf.disc)));
print("clgp ", bnf.clgp.cyc, "  regulator ", bnf.reg);
print("polredabs ", polredabs(F));
foreach([2,5,29,1009], p, print(p, ": ", apply(pr->[pr.e,pr.f], idealprimedec(bnf,p))));
print("factor over Q_p: ");
foreach([2,5,29,1009], p, print(p, ": ", factorpadic(F,p,10)[,1]~ ));
