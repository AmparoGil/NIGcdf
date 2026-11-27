function [F, G]=Fnig(x,alpha, beta, mu, delta)
% [F, G] = Fnig(x, alpha, beta, mu, delta)
% Cumulative distribution function F = P(X <= x) of the normal inverse
% Gaussian distribution and its complement G = 1 - F (x must be scalar).
% The smaller of F and G is computed directly, the other one as 1 minus it;
% for x > x0 the symmetry F(x;alpha,beta,mu,delta) = 1 - F(-x;alpha,-beta,-mu,delta)
% is used.
gam= sqrt((alpha-beta)*(alpha+beta));
x0= mu+beta*delta/gam;
if x > x0
  G= Fnigcore(-x, alpha, -beta, -mu, delta);
  F= 1-G;
else
  F= Fnigcore(x, alpha, beta, mu, delta);
  G= 1-F;
end
end

function Fun=Fnigcore(x,alpha, beta, mu, delta)
% Representation of F in terms of erfc and U(z,r); for r_- < 0, F^- is
% computed with the symmetry relation of U, so that U is used only for r >= 0
xi= x-mu; gam= sqrt((alpha-beta)*(alpha+beta));
omega= sqrt(xi^2+delta^2);
z= 2*alpha*omega;
sqrtz= sqrt(z);
tau= atan2(gam, beta);    % = arccos(beta/alpha), 0 < tau < pi
nu= atan2(delta, xi);     % = arccos(xi/omega),   0 < nu  < pi
nuplustau= nu+tau;
rhom= sin(nuplustau/2);
rm= cos(nuplustau/2);
zetam= rhom*sqrtz;
numintau= nu-tau;
rhop= sin(numintau/2);
rp= cos(numintau/2);
etap= sin(numintau/4)^2;
zetap= rhop*sqrtz;
up= Uzetarrho(z,etap,rp);
expzp= exp(-zetap^2);     % = exp(zetam^2-zetap^2-2*gam*delta)
Fp= errorfunction(zetap,true,false)/2-expzp*rhop*up/(2*pi);
erfcxm= errorfunction(zetam,true,true);   % exp(zetam^2)*erfc(zetam)
if rm >= 0
  um= Uzetarrho(z,sin(nuplustau/4)^2,rm);
  Fm= expzp*(erfcxm/2-rhom*um/(2*pi));
else
  um= Uzetarrho(z,cos(nuplustau/4)^2,-rm);
  Fm= expzp*(-erfcxm/2+rhom*um/(2*pi));
end
Fun=Fp+Fm;
end

function y = errorfunction(x, erfc_flag, expo)
%if (erfc and not expo) then erfc(x);
%if (erfc and expo and x>0) then erfc( x )*exp( x*x );
%if not erfc then erf(x)
    oneoversqrtpi = 0.5641895835477563;
    r = zeros(1, 9);
    s = zeros(1, 9);
    function val = fraction(x, n)
        a = r(n+1);  
        b = 1;
        for k = n-1:-1:0
            a = a*x + r(k+1);
            b = b*x + s(k+1);
        end
        val = a / b;
    end
    if erfc_flag
        if x < -6.5
            y = 2;
        elseif x < 0
            y = 2 - errorfunction(-x, true, false);
        elseif x == 0
            y = 1;
        elseif x < 0.5
            if expo
                y = exp(x * x);
            else
                y = 1;
            end
            y = y*(1 - errorfunction(x, false, false));
        elseif x < 4
            if expo
                y = 1;
            else
                y = exp(-x * x);
            end
            r = [1.230339354797997253e3, 2.051078377826071465e3, 1.712047612634070583e3, ...
                 8.819522212417690904e2, 2.986351381974001311e2, 6.611919063714162948e1, ...
                 8.883149794388375941e0, 5.641884969886700892e-1, 2.153115354744038463e-8];
            s = [1.230339354803749420e3, 3.439367674143721637e3, 4.362619090143247158e3, ...
                 3.290799235733459627e3, 1.621389574566690189e3, 5.371811018620098575e2, ...
                 1.176939508913124993e2, 1.574492611070983473e1];
            y = y * fraction(x, 8);
        else
            z = x * x;
            if expo
                y = 1;
            else
                y = exp(-z);
            end
            z = 1 / z;
            r = [6.587491615298378032e-4, 1.608378514874227663e-2, 1.257817261112292462e-1, ...
                 3.603448999498044394e-1, 3.053266349612323440e-1, 1.631538713730209785e-2];
            s = [2.335204976268691854e-3, 6.051834131244131912e-2, 5.279051029514284122e-1, ...
                 1.872952849923460472e0, 2.568520192289822421e0];
            y = y * (oneoversqrtpi - z * fraction(z, 5)) / x;
        end
    else
        if x == 0
            y = 0;
        elseif abs(x) > 6.5
            y = x / abs(x);
        elseif x > 0.5
            y = 1 - errorfunction(x, true, false);
        elseif x < -0.5
            y = errorfunction(-x, true, false) - 1;
        else
            r = [3.209377589138469473e3, 3.774852376853020208e2, 1.138641541510501556e2, ...
                 3.161123743870565597e0, 1.857777061846031527e-1];
            s = [2.844236833439170622e3, 1.282616526077372276e3, 2.440246379344441733e2, ...
                 2.360129095234412093e1];
            z = x * x;
            y = x * fraction(z, 4);
        end
    end
end

function u=Uzetarrho(z, eta, r)
if z <= 0.5
  u= Usmallz(z,eta, r);
elseif z < 50 
  u= Utrap(z,eta,r);
else
  u= Ulargez(z,eta,r);
end 
end

function u2=Usmallz(z, eta, r)
% Convergent expansion for small z, U = R1 + R2 + R3
if eta == 0
  % r = 1: R1 = 2, R2 = -2*sqrt(pi*z), and the sum R3dzeta vanishes
  u2= 2-2*sqrt(pi*z)+R3zeta(z,0);
  return
end
lambda= 4*z*eta*(1-eta);
r1eta= 2*asin(sqrt(eta))/sqrt(eta*(1-eta));
r2zeta= -pi*sqrt(z/lambda)*exp(lambda)*errorfunction(sqrt(lambda), false, false);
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

function u = Utrap(z, eta, r)
eps_val=1e-10;
if z <= 0
    error('z must be positive');
end
integrand = @(s) exp(-z*s.^2) ./ ...
    (sqrt(1+s.^2).*(sqrt(1+s.^2)+r));
% trapezoidal rule; the integrand is negligible for s > s0
s0=sqrt(log(1e18)/z);
u=2*trap(integrand, 0, s0, false, eps_val);
end

function ts = trapsum(integrand, a, b, h, d, sym)
if sym
  ts=2*trapsum(integrand, (a+b)/2, b, h, d, false);
else
  s=0;
  if d == 0
    s = (integrand(a)+integrand(b))/2;
    aa = a + h;
    bb = b - h/2;
  else
    aa = a + d;
    bb = b;
  end
  while aa < bb
    s = s + integrand(aa);
    aa = aa + h;
  end
  ts = s*h;
end
end

function p = trap(integrand, a, b, sym, eps_val)
e = eps_val^(0.75);
h = (b-a)/8;
p = trapsum(integrand, a, b, h, 0, sym);
nc = 0;
v = e + 1;
while (v > e) && (nc < 6)
  nc = nc + 1;
  q = trapsum(integrand, a, b, h, h/2, sym);
  if abs(q) > 0
    v = abs(p/q - 1);
  else
    v = 0;
  end
  p = (p + q)/2;
  h = h/2;
end
end

function U2=Ulargez(z, eta, r) 
% Asymptotic expansion for large z, with scaled coefficients;
% if z*(1+r) is not large enough, Utrap is used
w=1/(z*(1+r)); 
e= eps/10;
r2=r*r;
r3=r2*r;
r4=r3*r;
r5=r4*r;
r6=r5*r;
r7=r6*r;
r8=r7*r;
r9=r8*r;
r10=r9*r;
vk(11)= 654729075/268435456*(46189*r10+508079*r9+...
        2537964*r8+7594444*r7+15109094*r6+20942922*r5+...
        20560540*r4+14188460*r3+6631845*r2+1913615*r+262144);
if abs(vk(11)*w^10) > e 
  U2= Utrap(z, eta, r); 
else 
  vk(1)= 1; 
  vk(2)= -1/4*(2+r);
  vk(3)= 3/32*(3*r2+9*r+8);
  vk(4)= -15/128*(5*r3+20*r2+29*r+16);
  vk(5)= 105/2048*(35*r4+175*r3+345*r2+325*r+128);
  vk(6)= -945/8192*(63*r5+378*r4+938*r3+1218*r2+843*r+256);
  vk(7)= 10395/65536*(231*r6+1617*r5+4830*r4+7938*r3+7651*r2+...
         4165*r+1024);
  vk(8)= -135135/262144*(429*r7+3432*r6+11979*r5+23760*r4+...
          29115*r3+22248*r2+9949*r+2048);
  vk(9)= 2027025/8388608*(6435*r8+57915*r7+231231*r6+536679*r5+...
         795465*r4+775665*r3+490005*r2+185517*r+32768);
  vk(10)=-34459425/33554432*(12155*r9+121550*r8+546260*r7+1451450*r6+...
        2520518*r5+2978690*r4+2408780*r3+1295030*r2+424415*r+65536);
  s= 1; d= 1; k= 1; wk= 1; 
  while d > eps && k < 11 
    wk= wk*w; term= vk(k+1)*wk; 
    s= s + term; 
    d= abs(term/s); 
    k= k+1;
  end
  U2= sqrt(pi/z)*s/(1+r);
end  
end
