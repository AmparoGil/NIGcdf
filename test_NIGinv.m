% test_NIGinv.m  -  test of NIGinvMatlab (requires Fnig.m)
%
% Part 1: table of numerical tests of the inversion method in the paper
%         (beta = 1.5, mu = 3.2).
% Part 2: comparison with reference values; xq is the quantile computed by
%         bracketing, with F obtained by quadrature of the density.
%         Expected: x0, x1, x2 agree with the reference values to ~1e-12
%         (relative); xN agrees with xq to ~1e-12 (relative to max(|xq|,delta)).
% Part 3: range of validity (table of the summary of the algorithm).
% Part 4: test values of the summary of the algorithm.
% Part 5: besselk(1,t,1) = exp(t)*K_1(t), used in Newton's method, compared
%         with the trapezoidal rule.

%% Part 1: table of the paper
beta= 1.5; mu= 3.2;
A= [2.1 6.3 10.7];  D= [6.5 10.2 30.5];  P= [0.43 0.70 0.23];
fprintf('Part 1: table of the paper\n');
fprintf('%6s %6s %6s %12s %12s %10s %10s\n', 'alpha', 'delta', 'f', ...
        'x0', 'x1', 'err(x1)', 'err(x2)');
for alpha = A
  for j = 1:3
    delta= D(j); f= P(j);
    [x1, x0, x2]= NIGinvMatlab(f, alpha, beta, mu, delta);
    e1= abs(Fnig(x1, alpha, beta, mu, delta)/f-1);
    e2= abs(Fnig(x2, alpha, beta, mu, delta)/f-1);
    fprintf('%6.1f %6.1f %6.2f %12.7g %12.7g %10.1e %10.1e\n', ...
            alpha, delta, f, x0, x1, e1, e2);
  end
end

%% Part 2: reference values
T = [ % f  alpha  beta  mu  delta  x0  x1  x2  xq
  0.567     5.649  3.575  2.42  7.34  8.704417872132877e+00 8.607062100101572e+00 8.608804012156863e+00 8.608763997701365e+00  % example of the paper
  0.43      2.1    1.5    3.2   6.5   9.314626763823366e+00 8.998500465941744e+00 9.016452491536793e+00 9.015197923555673e+00  % table of the paper
  0.7       6.3    1.5    3.2   10.2  6.403484178298227e+00 6.379045039004088e+00 6.379322101975628e+00 6.379318009727726e+00  % table of the paper
  0.23      10.7   1.5    3.2   30.5  6.255597400111835e+00 6.250395947695783e+00 6.250408202312011e+00 6.250408164339276e+00  % table of the paper
  0.5       2      0.8    0     3     1.309307341415955e+00 1.191105984204791e+00 1.205703819155936e+00 1.203722003338532e+00  % f = 1/2
  1e-06     1      -0.5   0     1     -2.428593480902212e+01 -1.949484040638482e+01 -1.968674695091436e+01 -1.969186796612385e+01  % left tail, w = 2
  0.999999  1      0.9    0     25    2.068983867073181e+02 1.978363887167003e+02 1.980192491885012e+02 1.980143464559076e+02  % right tail, w = 50
];
fprintf('\nPart 2: reference values (relative differences)\n');
fprintf('%-12s %9s %9s %9s %9s %4s\n', 'f', 'x0', 'x1', 'x2', 'xN', 'nit');
for i = 1:size(T,1)
  [x1, x0, x2, xN, nit]= NIGinvMatlab(T(i,1), T(i,2), T(i,3), T(i,4), T(i,5), true);
  r= @(a,b) abs(a-b)/max(abs(b), T(i,5));
  fprintf('%-12.6g %9.1e %9.1e %9.1e %9.1e %4d\n', T(i,1), r(x0,T(i,6)), ...
          r(x1,T(i,7)), r(x2,T(i,8)), r(xN,T(i,9)), nit);
end

%% Part 3: range of validity
% largest relative errors of x1 and x2 for beta/alpha and f in the sets below,
% and largest number of Newton steps, started at x1, to reach a relative
% accuracy of 1e-12
wvals  = [1 2 5 10 20 50 100 500 1000];
bavals = [-0.9 0 0.5 0.9];
fvals  = [1e-6 1e-3 0.05 0.95 1-1e-3 1-1e-6];
alpha= 1; mu= 0;                    % only w and beta/alpha matter
fprintf('\nPart 3: range of validity\n');
fprintf('%6s %12s %12s %8s\n', 'w', 'err(x1)', 'err(x2)', 'Newton');
for w = wvals
  delta= w/(2*alpha);
  e1= 0; e2= 0; nmax= 0;
  for ba = bavals
    beta= ba*alpha;
    for f = fvals
      [x1, x0, x2]= NIGinvMatlab(f, alpha, beta, mu, delta);
      e1= max(e1, relerr(x1, f, alpha, beta, mu, delta));
      e2= max(e2, relerr(x2, f, alpha, beta, mu, delta));
      nmax= max(nmax, newtonsteps(x1, f, alpha, beta, mu, delta, 1e-12));
    end
  end
  fprintf('%6g %12.1e %12.1e %8d\n', w, e1, e2, nmax);
end

%% Part 4: test values of the summary
fprintf('\nPart 4: test values of the summary\n');
cases= [0.567 5.649 3.575 2.42 7.34;
        0.70  6.3   1.5   3.2  10.2];
for i = 1:size(cases,1)
  f= cases(i,1); alpha= cases(i,2); beta= cases(i,3); mu= cases(i,4); delta= cases(i,5);
  w= 2*alpha*delta;
  gam= sqrt((alpha-beta)*(alpha+beta)); tau= atan2(gam, beta);
  c= sqrt((alpha+beta)/(2*alpha)); s= sqrt((alpha-beta)/(2*alpha));
  chi0= erfcinv(2*f)/sqrt(w);
  p= chi0/sqrt(2); q= sqrt(p^2+s*c);
  if p >= 0, ss= (p+q)/c; else, ss= s/(q-p); end
  nu0= 2*atan(ss^2);
  w0= sqrt(sin(nu0))*(tan((nu0-tau)/4)-cot((nu0+tau)/2));
  chi1= log1p(-chi0*w0)/(2*chi0);
  [x1, x0, x2]= NIGinvMatlab(f, alpha, beta, mu, delta);
  fprintf('alpha=%g beta=%g mu=%g delta=%g f=%g (w=%.8g)\n', alpha, beta, mu, delta, f, w);
  fprintf('chi0 = %.10f   w0 = %.10f   chi1 = %.10f\n', chi0, w0, chi1);
  xs= [x0 x1 x2]; names= {'x0','x1','x2'};
  for k = 1:3
    fprintf('%s = %.9f   F(%s) = %.10f\n', names{k}, xs(k), names{k}, ...
            Fnig(xs(k), alpha, beta, mu, delta));
  end
end

%% Part 5: besselk(1,t,1) against the trapezoidal rule
fprintf('\nPart 5: besselk(1,t,1) versus trapezoidal rule\n');
t= logspace(-3, 9, 700);
d= zeros(size(t));
for i = 1:numel(t)
  d(i)= abs(besselk(1, t(i), 1)/K1scaled_trap(t(i))-1);
end
fprintf('t in [1e-3,1e9]: max rel. difference %.1e\n', max(d));

%% Local functions
function e = relerr(x, f, alpha, beta, mu, delta)
% relative error in F for f < 1/2 and in G = 1-F for f > 1/2
[F, G]= Fnig(x, alpha, beta, mu, delta);
if f < 0.5
  e= abs(F/f-1);
else
  e= abs(G/(1-f)-1);
end
end

function n = newtonsteps(x, f, alpha, beta, mu, delta, tol)
% number of Newton steps needed to reach a relative accuracy tol
gam= sqrt((alpha-beta)*(alpha+beta));
for n = 0:30
  [F, G]= Fnig(x, alpha, beta, mu, delta);
  if f < 0.5
    res= F-f;      rel= abs(res)/f;
  else
    res= (1-f)-G;  rel= abs(res)/(1-f);
  end
  if rel < tol, return; end
  q= sqrt(delta^2+(x-mu)^2);
  p= alpha*delta/pi*besselk(1, alpha*q, 1)/q*exp(delta*gam+beta*(x-mu)-alpha*q);
  x= x-res/p;
end
n= NaN;
end

function v = K1scaled_trap(x)
% exp(x)*K_1(x) = int_0^inf exp(-2x sinh^2(u/2)) cosh(u) du, trapezoidal rule
T= 2*asinh(sqrt(25/x));
vold= NaN;
for n = 2.^(5:16)
  u= linspace(0, T, n+1); h= u(2)-u(1);
  g= exp(-2*x*sinh(u/2).^2).*cosh(u);
  v= h*(sum(g)-(g(1)+g(end))/2);
  if abs(v/vold-1) < 2e-16, return; end
  vold= v;
end
end
