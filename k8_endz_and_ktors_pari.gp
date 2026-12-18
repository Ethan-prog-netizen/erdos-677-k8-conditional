default(parisizemax, "512M");
f_val(t) = (t+5)*(t+3)*(t-1)*(t-7);

/* Compute L_p(T) for small prime p <= 47 cleanly */
euler_poly(A, B, p) =
{
  my(N1, N2, N3, invB = Mod(B, p)^(-1), lam = Mod(A, p)*invB);
  my(cnt1 = vector(p));
  for(x=0, p-1, my(v = lift(Mod(f_val(x), p))); cnt1[v+1]++);
  N1 = 0;
  for(v=0, p-1,
    my(w = lift(lam * v));
    N1 += cnt1[v+1] * cnt1[w+1];
  );
  N1 += #polrootsmod(T^4 - lam, p);

  my(T2 = ffinit(p, 2, 'u), g2 = ffgen(T2));
  my(c2 = Map());
  for(a=0, p-1, for(b=0, p-1,
    my(e = a + b*g2, v = f_val(e), cur = 0);
    if(mapisdefined(c2, v, &cur), mapput(c2, v, cur+1), mapput(c2, v, 1));
  ));
  N2 = 0;
  for(a=0, p-1, for(b=0, p-1,
    my(e = a + b*g2, w = lam * f_val(e), cur = 0);
    if(mapisdefined(c2, w, &cur), N2 += cur);
  ));
  N2 += #polrootsff(x^4 - lam*g2^0);

  my(T3 = ffinit(p, 3, 'u), g3 = ffgen(T3));
  my(c3 = Map());
  for(a=0, p-1, for(b=0, p-1, for(c=0, p-1,
    my(e = a + b*g3 + c*g3^2, v = f_val(e), cur = 0);
    if(mapisdefined(c3, v, &cur), mapput(c3, v, cur+1), mapput(c3, v, 1));
  )));
  N3 = 0;
  for(a=0, p-1, for(b=0, p-1, for(c=0, p-1,
    my(e = a + b*g3 + c*g3^2, w = lam * f_val(e), cur = 0);
    if(mapisdefined(c3, w, &cur), N3 += cur);
  )));
  N3 += #polrootsff(x^4 - lam*g3^0);

  my(s1 = p + 1 - N1, s2 = p^2 + 1 - N2, s3 = p^3 + 1 - N3);
  my(a1 = -s1);
  my(a2 = (s1^2 - s2)/2);
  my(a3 = (-s1^3 + 3*s1*s2 - 2*s3)/6);
  x^6 + a1*x^5 + a2*x^4 + a3*x^3 + p*a2*x^2 + p^2*a1*x + p^3;
};

{
curves = [[3,1],[5,1],[5,3],[7,1],[7,3],[7,5],[15,1],[15,7],[21,1],[21,5],[35,1],[35,3],[105,1]];
gpoly = t^3 - 21*t - 16;
hpoly = polresultant(gpoly, u - f_val(t), t);

for(ci = 1, #curves,
  my(A = curves[ci][1], B = curves[ci][2]);
  my(R = polresultant(hpoly, B^3 * subst(hpoly, u, A*u/B), u));
  my(good_w = List(), deg1_p = List(), g_all = 0);
  forprime(p = 11, 137,
    if((A*B) % p == 0 || R % p == 0, next);
    my(need_w = (#good_w < 2));
    my(has_deg1 = (#polrootsmod(T^4 - Mod(A, p)/Mod(B, p), p) >= 1));
    my(need_t = (g_all != 1 && has_deg1));
    if(!need_w && !need_t, if(!need_w && g_all == 1, break); next);

    my(P = euler_poly(A, B, p));
    my(a3 = polcoeff(P, 3));
    if(need_w && (a3 % p != 0) && polisirreducible(P),
      my(Res = polresultant(P, subst(P, x, x*y), x) / (y - 1)^6);
      my(ok_hz = 1);
      for(r = 2, 120, if(gcd(Res, polcyclo(r, y)) != 1, ok_hz = 0; break));
      if(ok_hz,
        my(gal = polgalois(P));
        if(gal[1] == 48,
          my(a1 = polcoeff(P, 5), a2 = polcoeff(P, 4));
          my(Q = y^3 + a1*y^2 + (a2 - 3*p)*y + (a3 - 2*p*a1));
          my(is_new = 1);
          if(#good_w == 1,
            if(nfisisom(good_w[1][3], Q) != 0, is_new = 0);
          );
          if(is_new, listput(good_w, [p, P, Q, gal[1]]));
        );
      );
    );
    if(has_deg1 && g_all != 1,
      my(ord = subst(P, x, 1));
      listput(deg1_p, [p, ord]);
      g_all = gcd(g_all, ord);
    );
    if(#good_w >= 2 && g_all == 1, break);
  );
  print("Q_{", A, ",", B, "}: End=Z primes=[", good_w[1][1], ",", good_w[2][1], "] (gal=48, cubics non-isom); K-deg1=", apply(z->z[1], Vec(deg1_p)), " orders=", apply(z->z[2], Vec(deg1_p)), " gcd=", g_all);
);
}
quit;
