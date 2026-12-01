\\ Coordinates w.r.t. D_1..D_4 of the rational points of C of height <= 10^4 (search over [-6,6]^4, Cantor over Q).
\\ Run here: gp -q rational_point_coordinates.gp
\\ Expected: every point found, with the coordinates listed in Section 3 of the paper (stored: rational_point_coordinates.out).
read("../lib/jacobian.gp");
D = vector(4, k, [x - [-10,-5,0,5][k], 125 + 0*x]); z = [x^0, 0*x];
pts = hyperellratpoints(F0, 10^4);
T = Map();
{forvec(a = vector(4,i,[-6,6]), my(R = z); for(k=1,4, R = jadd(R, jmul(a[k], D[k], F0), F0));
  if(poldegree(R[1]) == 1, mapput(T, [-polcoef(R[1],0), polcoef(R[2],0)], a)));}
{foreach(pts, P, my(a); if(#P == 2 && mapisdefined(T, P, &a), print(P, " -> ", a), print(P, " -> not found")));}
