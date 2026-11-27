% test_Fnig.m  -  checks Fnig against reference values
% Reference values: adaptive quadrature of the NIG density (relative accuracy ~1e-13).
% Expected: all relative errors below ~1e-12.
T = [ % x  alpha  beta  mu  delta  Fref  Gref
  0            0.1     0       0      1      4.9999999999999994e-01 4.9999999999999994e-01  % beta = 0, x = mu, z = 0.2
  8.7          0.15    0.1     8      0.01   9.9510488270282671e-01 4.8951172971720544e-03  % Table 1, small-z branch
  8.7          1.3     0.1     8      0.8    8.3363098146177594e-01 1.6636901853822386e-01  % Table 1, trapezoidal branch
  8.608804012  5.649   3.575   2.42   7.34   5.6700936633765475e-01 4.3299063366234664e-01  % Example 6.4
  6.2504082    10.7    1.5     3.2    30.5   2.3000000635883974e-01 7.6999999364116078e-01  % Table 2, large-z branch
  0            1       1e-09   0      1      4.9999999963570607e-01 5.0000000036429393e-01  % tiny beta
  1e-09        1       0.3     0      1      3.9092477961814059e-01 6.0907522038185946e-01  % x close to mu
  -50          1       -0.99   0      1      2.7087725938644516e-02 9.7291227406135550e-01  % r_- close to -1
  -200         1       -0.999  0      1      2.3645779601446065e-02 9.7635422039855390e-01  % r_- close to -1
  -10          2       0.5     0      1      5.9636758793658014e-13 9.9999999999940392e-01  % left tail
  15           2       0.5     0      1      9.9999999999324585e-01 6.7544564796571446e-12  % right tail
  30           2       0.5     0      1      9.9999999999999978e-01 4.2812624603772868e-22  % far right tail
];
fprintf('%10s %8s %8s %11s %11s\n','x','alpha','beta','relerr F','relerr G');
for i = 1:size(T,1)
  [F, G] = Fnig(T(i,1), T(i,2), T(i,3), T(i,4), T(i,5));
  eF = abs(F/T(i,6)-1); eG = abs(G/T(i,7)-1);
  fprintf('%10.4g %8.4g %8.3g %11.1e %11.1e\n', T(i,1), T(i,2), T(i,3), eF, eG);
end
