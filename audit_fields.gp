\\ Independent absolute discriminant computation with PARI/GP.
\\ Construct primitive-element polynomials by resultants, then infer relative
\\ discriminant norms from the tower identity for maximal-order discriminants.
assert_equal(got, expected, label) = {
  if(got != expected, error(Str(label, ": got ", got, "; expected ", expected)));
};

audit_fields() = {
  my(f = y^4 - 9*y^2 + 19, eta = -534*y^3 - 684*y^2 + 2868*y + 5643);
  my(b = [y^2-2, 2*y^3-y^2-10*y+10, 3, 10*y^3-16*y^2-56*y+95,
          3*y^2-8, y^2-4*y+5, y^2-1, 2*y^3-3*y^2-10*y+22]);
  my(g, dK, h, dL, norm, n, hmr_base, hmr_discriminant);
  default(factor_proven, 1);
  print("PARI version = ", version(), ", factor_proven = ", default(factor_proven));
  assert_equal(polisirreducible(f), 1, "quartic irreducibility");
  assert_equal(polsturm(f), 4, "quartic signature");
  g = polresultant(f, (x-y)^2 - eta, y);
  assert_equal(polisirreducible(g), 1, "octic irreducibility");
  assert_equal(poldegree(g), 8, "octic degree");
  assert_equal(polsturm(g), 8, "octic signature");
  dK = nfdisc(g);
  assert_equal(dK, 2^12*3^4*5^6*11*19^5*41^2*89, "octic field discriminant");
  print("octic resultant = ", g);
  print("disc(K) = ", dK);

  for(i = 1, #b,
    \\ Eliminate y from the polynomial for y + sqrt(eta) + sqrt(b[i]).
    h = polresultant(f, ((x-y)^2 - eta - b[i])^2 - 4*eta*b[i], y);
    assert_equal(poldegree(h), 16, Str("degree of relative extension ", i));
    assert_equal(polisirreducible(h), 1, Str("irreducibility ", i));
    assert_equal(polsturm(h), 16, Str("real roots ", i));
    dL = nfdisc(h);
    norm = dL / dK^2;
    assert_equal(norm, if(i == 7, 121, 1), Str("relative discriminant norm ", i));
    print("b[", i, "] = ", b[i], ", archimedean signature = (16,0), disc = ", dL,
          ", relative norm = ", norm);
    print("  absolute resultant = ", h);
  );
  n = 11*dK;
  assert_equal(n, 232367875875013824000000, "rd(B)^8");
  assert_equal((833243646812031/10^12)^8 < n && n < (833243646812032/10^12)^8,
               1, "rational enclosure of rd(B)");
  hmr_base = x^12 - 56966*x^10 + 959048181*x^8 - 5946482981439*x^6 +
             14419821937918124*x^4 - 12705425979835529941*x^2 + 3527053069602078368989;
  assert_equal(polisirreducible(hmr_base), 1, "HMR base irreducibility");
  assert_equal(polsturm(hmr_base), 12, "HMR base real roots");
  hmr_discriminant = nfdisc(hmr_base);
  assert_equal(hmr_discriminant, 7^10*13^7*29^4*41^4*97*113^2, "HMR base discriminant");
  assert_equal(13*hmr_discriminant^2 < (85757/100)^24, 1, "HMR tower cap");
  assert_equal(n^3 < 13*hmr_discriminant^2, 1, "FS vs HMR cap");
  print("rd(B)^8 = ", n);
  print("833.243646812031 < rd(B) < 833.243646812032 (integer power comparison)");
  print("disc(HMR base) = ", hmr_discriminant);
  print("rd(B) < (13 * disc(HMR base)^2)^(1/24) < 857.57");
  print("PASS");
};
iferr(audit_fields(), E, print(E); quit(1));
quit(0);
