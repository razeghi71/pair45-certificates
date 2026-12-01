\\ Bad primes of D_{k,l}: binom(x,k) = binom(y,l). The affine model is singular mod p iff
\\ binom(.,k) and binom(.,l) have a common critical value mod p; R = Res_s of the two
\\ critical-value polynomials. Also p | k! l! is excluded (leading forms).
bin(z,k)=prod(i=0,k-1,z-i)/k!;
cv(k,v)=my(f=bin(x,k)); polresultant(deriv(f,x), f - v, x);
{
for(k=2,6, for(l=k+1,7,
  my(A=cv(k,'s), B=cv(l,'s), R=polresultant(A,B,'s), d=gcd(k,l));
  my(g=((k-1)*(l-1)+1-d)/2);
  my(F=factor(numerator(R)*denominator(R))[,1]~);
  print("k=",k," l=",l," d=",d," genus=",g," R!=0:",R!=0," primes(R)=",select(p->p<10^6,F))
))
}
