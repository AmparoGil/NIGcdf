function [x1, x0, x2, xN, nit] = NIGinvMatlab(f, alpha, beta, mu, delta, newton)
%----------------------------------------------------------------
% [x1, x0, x2, xN, nit] = NIGinvMatlab(f, alpha, beta, mu, delta, newton)
%
% Approximations of the solution x of F(x; alpha, beta, mu, delta) = f,
% 0 < f < 1, for the normal inverse Gaussian distribution, by the
% asymptotic inversion method with large parameter w = 2*alpha*delta.
% The steps follow the document "Asymptotic inversion of the normal
% inverse Gaussian cumulative distribution function: summary of the
% algorithm" (Steps 1-6).
%
%   x0  : one term,    chi0                       (Step 3)
%   x1  : two terms,   chi0 + chi1/w              (Step 4)
%   x2  : three terms, chi0 + chi1/w + chi2/w^2   (Step 5)
%   xN  : Newton refinement started at x2         (Step 6, only if
%         newton = true; requires Fnig.m). nit = number of Newton steps.
%
%----------------------------------------------------------------
if nargin < 6, newton = false; end
% Step 1
gam= sqrt((alpha-beta)*(alpha+beta));
w= 2*alpha*delta;
tau= atan2(gam, beta);                 % = arccos(beta/alpha)
cphi= sqrt((alpha+beta)/(2*alpha));    % cos(tau/2)
sphi= sqrt((alpha-beta)/(2*alpha));    % sin(tau/2)
% Step 2
chi0= inverfc(2*f)/sqrt(w);
% Step 3
s0= ssolve(chi0, cphi, sphi);
x0= Xofs(s0, mu, delta);
nu0= 2*atan(s0^2);
% Step 4
w0= sqrt(sin(nu0))*(tan((nu0-tau)/4)-cot((nu0+tau)/2));
if chi0 == 0
  chi1= -w0/2;
else
  chi1= log1p(-chi0*w0)/(2*chi0);
end
x1= Xofs(ssolve(chi0+chi1/w, cphi, sphi), mu, delta);
% Step 5
if nargout >= 3 || newton
  if abs(chi0) < 1e-4
    % removable singularity at chi0 = 0: two terms of the expansion
    % chi2 = c0 + c1*chi0 + O(chi0^2), with k = beta/alpha
    k= beta/alpha; s2= (gam/alpha)^2;     % s2 = 1 - k^2
    c0= -k*(9-5*k^2)/(12*s2^0.75);
    c1= (33-72*k^2+44*k^4)/(32*s2);
    chi2= c0+c1*chi0;
  else
    chi2= chi2val(chi0, cphi, sphi, tau);
  end
  x2= Xofs(ssolve(chi0+chi1/w+chi2/w^2, cphi, sphi), mu, delta);
end
% Step 6
xN= NaN; nit= 0;
if newton
  [xN, nit]= nignewton(x2, f, alpha, beta, mu, delta, gam);
end
end

function s = ssolve(chi, cphi, sphi)
% Explicit solution of the equation for y: s = exp(-y/2) = sqrt(tan(nu/2)) is the
% positive root of cphi*s^2 - sqrt(2)*chi*s - sphi = 0.
p= chi/sqrt(2); q= sqrt(p^2+sphi*cphi);
if p >= 0
  s= (p+q)/cphi;
else
  s= sphi/(q-p);      % same root, without cancellation
end
end

function x = Xofs(s, mu, delta)
% x = mu + delta*sinh(y), with s = exp(-y/2)
x= mu+delta*(1/s^2-s^2)/2;
end

function chi2 = chi2val(chi0, cphi, sphi, tau)
% chi2, with w0, w1 and the derivatives w0' = dw0/dchi0,
% chi1' = dchi1/dchi0 written in terms of nu (Step 5 of the summary).
nu= 2*atan(ssolve(chi0, cphi, sphi)^2);
sn= sin(nu);
A= tan((nu-tau)/4)-cot((nu+tau)/2);
w0= sqrt(sn)*A;
rhop= sin((nu-tau)/2); rhom= sin((nu+tau)/2);
rp= cos((nu-tau)/2);   rm= cos((nu+tau)/2);
u1p= -(2+rp)/(4*(1+rp)^2); u1m= -(2+rm)/(4*(1+rm)^2);
w1= sn^1.5*(rhop*u1p+rhom*u1m+1/(2*rhom^3));
dA= 1/(4*cos((nu-tau)/4)^2)+1/(2*sin((nu+tau)/2)^2);
w0p= 2*sn^1.5/rhom*(cos(nu)/(2*sqrt(sn))*A+sqrt(sn)*dA);
chi1= log1p(-chi0*w0)/(2*chi0);
chi1p= -(w0+chi0*w0p)/(2*chi0*(1-chi0*w0))-chi1/chi0;
num= w0*(-2*chi0*chi1^2+2*chi0*chi1p+2*chi1)+2*chi0*w1+2*chi1^2 ...
     -2*chi1p-w0p+2*chi0*chi1*w0p;
chi2= num/(4*chi0*(chi0*w0-1));
end

function [x, nit] = nignewton(x, f, alpha, beta, mu, delta, gam)
% Newton's method for F(x) = f (for f > 1/2, for G(x) = 1-f), with the
% density p computed with the scaled function exp(t)*K_1(t). It stops when
% the relative residual is below tol or no longer decreases.
tol= 1e-13; maxit= 20; relold= Inf; xold= x;
for nit= 1:maxit
  [F, G]= Fnig(x, alpha, beta, mu, delta);
  if f <= 0.5
    res= F-f;      rel= abs(res)/f;
  else
    res= (1-f)-G;  rel= abs(res)/(1-f);
  end
  if rel < tol
    nit= nit-1;
    return
  end
  % second stopping criterion: the residual no longer decreases (the
  % accuracy of F is reached, e.g. in the tails); return the best iterate
  if rel >= relold
    x= xold; nit= nit-2;
    return
  end
  relold= rel; xold= x;
  q= sqrt(delta^2+(x-mu)^2);
  K1s= besselk(1, alpha*q, 1);            % exp(alpha*q)*K_1(alpha*q)
  if ~(isfinite(K1s) && K1s > 0)
    warning('NIGinvMatlab:besselk', 'besselk returned %g for argument %g', K1s, alpha*q);
  end
  p= alpha*delta/pi*K1s/q*exp(delta*gam+beta*(x-mu)-alpha*q);
  xnew= x-res/p;
  if ~isfinite(xnew)
    warning('NIGinvMatlab:newton', 'Newton step failed; last iterate returned');
    return
  end
  x= xnew;
end
warning('NIGinvMatlab:newton', 'Newton did not reach the tolerance in %d steps', maxit);
end

function t = invq(x)
t = sqrt(-2 * log(x));    
t = t - (2.515517 + t*(0.802853 + t*0.010328)) / ...
            (1 + t*(1.432788 + t*(0.189269 + t*0.001308)));
end

function y = inverfc(x)
if x > 1
  y = -inverfc(2 - x);
  return;
end
y0=0.70710678 * invq(x/2);
f = erfc(y0) - x;
y02 = y0^2;
fp = -2/sqrt(pi) * exp(-y02);
c1 = -1/fp;
c2 = y0;
c3 = (4*y02 + 1)/3;
c4 = y0*(12*y02 + 7)/6;
c5 = (8*y02 + 7)*(12*y02 + 1)/30;
r = f * c1;
h = r*(1 + r*(c2 + r*(c3 + r*(c4 + r*c5))));
y = y0 + h;
end
