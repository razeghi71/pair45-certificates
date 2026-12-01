\\ Paper, Section 2: the genus-2 quotient C in the scaled model w^2 = 5v^5 - 25v^3 + 20v + 25
\\ (X = 5v, Y = 25w), hence disc 5^8 * 29^2 * 1009 instead of 5^20 * 29^2 * 1009.
\\ Prints irreducibility, disc = 5^8 * 29^2 * 1009, the rational points of naive height <= 10^4,
\\ and the reduction data from genus2red. Run: gp -q rational_points.gp
f = 5*x^5-25*x^3+20*x+25;
print("irreducible: ", polisirreducible(f), "  disc: ", factor(poldisc(f)));
print("ratpoints (h<=10^4): ", hyperellratpoints(f, 10^4));
print("genus2red: ", genus2red(f));
