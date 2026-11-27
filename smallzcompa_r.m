% smallzcompa_r.m
% Figure of the paper with the relative error of the convergent expansion of
% U(z,r) for small z, as a function of r, for z = 1, 2, 4, 6, 8.
% The expansion is computed with the functions of Fnig.m (Usmallz and its
% subfunctions, copied at the end of this script); the reference value of
% U(z,r) is computed with Matlab's integral.
% Output: smallzcompa_r.pdf (vector) and smallzcompa_r.png.
% Requires Matlab R2019b or later (local functions in scripts, yline,
% exportgraphics).

clear; close all;

zvals   = [1 2 4 6 8];
markers = {'o','s','^','v','d'};
nr      = 160;
rvals   = linspace(0.0025, 0.9975, nr);   % r in (0,1); eta = (1-r)/2
floorval = 1e-17;                         % errors equal to 0 are drawn at this level

err = zeros(numel(zvals), nr);
for iz = 1:numel(zvals)
  z = zvals(iz);
  for ir = 1:nr
    r   = rvals(ir);
    eta = (1-r)/2;
    us  = Usmallz(z, eta, r);
    g   = @(s) exp(-z*s.^2)./(sqrt(1+s.^2).*(sqrt(1+s.^2)+r));
    uref = 2*integral(g, 0, Inf, 'AbsTol', 0, 'RelTol', 1e-14);
    err(iz, ir) = abs(us/uref - 1);
  end
  e = err(iz,:);
  [emax, imax] = max(e);
  fprintf('z = %g: max rel. error %.1e (at r = %.4f); max for r >= 1/2: %.1e', ...
          z, emax, rvals(imax), max(e(rvals >= 0.5)));
  if any(e > 1e-8)
    fprintf('; error > 1e-8 for r <= %.4f', max(rvals(e > 1e-8)));
  end
  fprintf('\n');
end

figure('Units','centimeters','Position',[2 2 16 11]);
for iz = 1:numel(zvals)
  semilogy(rvals, max(err(iz,:), floorval), ['-' markers{iz}], ...
           'MarkerSize', 3, 'LineWidth', 0.8, ...
           'DisplayName', sprintf('$z=%g$', zvals(iz)));
  hold on
end
yline(1e-8, 'k:', 'LineWidth', 0.8, 'HandleVisibility', 'off');
hold off
xlim([0 1]); ylim([1e-17 1e-5]);
set(gca, 'YTick', 10.^(-17:2:-5), 'FontSize', 11);
xlabel('$r$', 'Interpreter', 'latex', 'FontSize', 14);
ylabel('Relative error', 'FontSize', 14);
legend('Interpreter', 'latex', 'NumColumns', 5, 'Location', 'north', ...
       'Box', 'off', 'FontSize', 11);

exportgraphics(gcf, 'smallzcompa_r.pdf', 'ContentType', 'vector');
exportgraphics(gcf, 'smallzcompa_r.png', 'Resolution', 200);

% ------------------------------------------------------------------------
% Functions of Fnig.m (erf is used instead of the function errorfunction)
% ------------------------------------------------------------------------

function u2=Usmallz(z, eta, r)
% Convergent expansion for small z, U = R1 + R2 + R3
if eta == 0
  % r = 1: R1 = 2, R2 = -2*sqrt(pi*z), and the sum R3dzeta vanishes
  u2= 2-2*sqrt(pi*z)+R3zeta(z,0);
  return
end
lambda= 4*z*eta*(1-eta);
r1eta= 2*asin(sqrt(eta))/sqrt(eta*(1-eta));
r2zeta= -pi*sqrt(z/lambda)*exp(lambda)*erf(sqrt(lambda));
u2= r1eta+r2zeta+R3zeta(z,eta)+R3dzeta(z,eta);
end

function r3=R3zeta(z, eta) 
% part of R3 without the terms with S_k(eta)
d= 1; r3= 0; k= 1;
while d > eps && k < 75
  gk= Gkzeta(k,z,eta); 
  r3= r3+gk; 
  d= abs(gk/r3); 
  k= k+1;
end   
end

function r3d=R3dzeta(z, eta) 
% part of R3 with the terms with S_k(eta)
d= 1; 
q= eta*(1-eta); t= -4*z*eta*q; 
tk= 1; sqrteta= sqrt(eta); 
sqrt1mineta= sqrt(1-eta);
r3d= 0; k= 0; k23= 1; 
eta2=eta*eta;
eta3=eta2*eta;
eta4=eta3*eta;
eta5=eta4*eta;
eta6=eta5*eta;
eta7=eta6*eta;
if abs(eta) < 0.01 
  fk(1)= 1 + 1/6*eta + 3/40*eta2 + 5/112*eta3 + 35/1152*eta4 +...          
         63/2816*eta5 + 231/13312*eta6 + 143/10240*eta7;
  fk(2)=1+9/10*eta+45/56*eta2+35/48*eta3+945/1408*eta4+...
         2079/3328*eta5+3003/5120*eta6+19305/34816*eta7;
else
  fk(1)= asin(sqrteta)/sqrteta; 
  fk(2)= 3/eta*(1/sqrt1mineta-fk(1));
end
while d > eps && k < 75 
  k23= k23+2;
  fk(k+3)= (2*k+5)*(k23*fk(k+1)-(k23-4*eta*(k+1))*fk(k+2))/(q*k23^2);
  k= k+1; tk= t*tk/k;
  term= tk/(k+1/2)*fk(k+1);
  r3d= r3d+term; d= abs(term/r3d); 
end
r3d= r3d/sqrt1mineta;
end

function Gk = Gkzeta(k, z, eta)
% k-th term of R3 without the term with S_k(eta)
eulergam= 0.5772156649015328606065;
sqrtpi= 1.772453850905516027298;
m=k*(2*k-1);
sumj=-eulergam+2*log(2)-log(z);
for j=1:k
  sumj=sumj+2/j-2/(2*j-1);
end
[f, fd]=Phiketa(k, eta);
Gk = 2*z^k*gamma(k + 0.5)/...
    (sqrtpi*(2*k-1)^2*(factorial(k))^2)*...
    (m*fd+(m*sumj+1)*f);
end

function [sumj,phiketad]=Phiketa(k, eta) 
% Phi(-k,eta) and Phi'(-k,eta) without S_k(eta)
n= 2*k-1; a= -n; c= 3/2-k; 
termj= 1; 
sumj= 1; summ= 0; sumjm= 0;
for j=0:n-1 
  summ= summ+2/(a+j)-1/(c+j);
  termj= termj*eta*(a+j)/(c+j);
  sumj= sumj+termj;
  sumjm= sumjm+termj*summ;  
end
phiketad= sumjm;
end
