\\ Direct search: all integer solutions of C(x,4) = C(y,5) with |y| <= 10^6 (which covers |x| <= 10^6).
\\ Run here: gp -q -s 2000000000 direct_search.gp
\\ Expected: exactly the 24 points of the main theorem, "equal to the claimed 24: 1" (stored: direct_search.out).
\\ D: 5x(x-1)(x-2)(x-3) = y(y-1)(y-2)(y-3)(y-4).
\\ 1) the 24 claimed points
P24 = concat(concat(vector(4,i,vector(5,j,[i-1,j-1]))), [[4,5],[-1,5],[9,9],[-6,9]]);
onD(x0,y0) = 5*x0*(x0-1)*(x0-2)*(x0-3) == y0*(y0-1)*(y0-2)*(y0-3)*(y0-4);
print("#claimed = ", #P24, " distinct: ", #Set(P24), " all on D: ", #select(p->onD(p[1],p[2]),P24) == 24);
\\ 2) for every integer y with |y| <= 10^6 find ALL integer x:
\\ x(x-3) = s, (x-1)(x-2) = s+2, so 5 s (s+2) = R, i.e. (s+1)^2 = R/5 + 1.
sols = List();
{for(y0 = -10^6, 10^6,
  my(R = y0*(y0-1)*(y0-2)*(y0-3)*(y0-4), r, s, d, sq);
  if(R % 5, error("R not div by 5"));
  if(!issquare(R/5 + 1, &r), next);
  foreach([r-1, -r-1], s,
    if(issquare(9 + 4*s, &d), foreach(Set([(3+d)/2, (3-d)/2]), x0,
      if(denominator(x0) == 1 && onD(x0, y0), listput(sols, [x0, y0]))))));}
sols = Set(sols);
print("solutions with |y|<=10^6: ", #sols, " ", sols);
print("equal to the claimed 24: ", sols == Set(P24));
\\ coverage of x: for |y| <= 10^6 every x with |x| <= X0 is covered, where 5x(x-1)(x-2)(x-3) <= max_{|y|<=10^6} |RHS|
\\ conversely, any solution with |x| <= 10^6 has |RHS| <= 5*(10^6+3)^4, so |y| is small:
yb = 0; while(abs(yb*(yb-1)*(yb-2)*(yb-3)*(yb-4)) <= 5*(10^6+3)^4 || abs((-yb)*(-yb-1)*(-yb-2)*(-yb-3)*(-yb-4)) <= 5*(10^6+3)^4, yb++);
print("any solution with |x|<=10^6 has |y| < ", yb);
