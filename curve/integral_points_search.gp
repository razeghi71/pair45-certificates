\\ Paper, Section 8 (direct search): all integer solutions of C(x,4) = C(y,5) with |y| <= 10^6,
\\ solving exactly for x. Expected output: 24 followed by the 24 solutions (Theorem 1.1).
\\ Run: gp -q -s 2000000000 integral_points_search.gp   (a few seconds)
S = List();
{
for(y = -10^6, 10^6,
  my(r = y*(y-1)*(y-2)*(y-3)*(y-4)/5 + 1, s);
  if(r >= 0 && issquare(r, &s),
    foreach([s, -s], t,
      my(d = 9 + 4*(t-1), e);
      if(issquare(d, &e),
        foreach([(3+e)/2, (3-e)/2], x, if(denominator(x) == 1, listput(S, [x, y])))))));
}
S = Set(S);
print(#S, " ", S);
