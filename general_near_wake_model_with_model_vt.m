% % this model aims to calculate the near-wake condition for any turbine
% conditions
function [a4i0,b4i0,sigma,Sud,vt0]=general_near_wake_model_with_model_vt(k,B,Ct,L,tke,D,Uinf)

% ------------model input-------
% B is the blockage ratio
% Ct is the turbine thrust coefficient
% L is the mixing length from the k-epsilon model
% D is the turbine diameter
% vt is the eddy visosty divided by Uinf used at the near-wake position
% -----------model output-------




I0 = (sqrt(2*tke/3)/Uinf); % calculate turbulence intensity
% Cmu = 0.09;
% vt = Cmu^0.25*L*sqrt(1.5)*I0;% nu t divided by Uinf



lz = D*sqrt(pi/B)/4;
ly = lz;
Ac = 4*lz*ly;
Ad = pi*D^2/4;
F = 1.3416;
k1 = 0.015;
ka = 0.5;% Gunn's constant
l0 = L;
km = ka*I0*l0;% Gunn assuming hub height is 40, z0 is 0.005

syms a4i0 b4i0 sigma vt
% eqns = [vt == F*(k1*(sqrt(7.12)*sigma)*(b4i0-a4i0)+km),Ct == (b4i0^2-a4i0^2)+k*(4*D*vt*(b4i0-a4i0)/(sigma^2)),b4i0-1 == (b4i0-a4i0)*2*pi*sigma^2*erf(lz/(sqrt(2)*sigma))*erf(ly/(sqrt(2)*sigma))/Ac,2*b4i0*(1-b4i0)/B+2*(b4i0-a4i0)*(2*b4i0-1)*2*pi*sigma^2*erf(lz/sqrt(2*sigma^2))*erf(ly/sqrt(2*sigma^2))/Ad-2*(b4i0-a4i0)^2*pi*sigma^2*erf(lz/sigma)*erf(ly/sigma)/Ad == (Ct-(b4i0-1)*(b4i0+2*a4i0-1)/B)];

eqns = [vt == F*(k1*(sqrt(7.12)*sigma)*(b4i0-a4i0)+km),Ct == (b4i0^2-a4i0^2)+k*(4*D*vt*(b4i0-a4i0)/(sigma^2)),b4i0-1 == (b4i0-a4i0)*2*pi*sigma^2*erf(lz/(sqrt(2)*sigma))*erf(ly/(sqrt(2)*sigma))/Ac,2*b4i0*(1-b4i0)/B+2*(b4i0-a4i0)*(2*b4i0-1)*2*pi*sigma^2*erf(lz/sqrt(2*sigma^2))*erf(ly/sqrt(2*sigma^2))/Ad-2*(b4i0-a4i0)^2*pi*sigma^2*erf(lz/sigma)*erf(ly/sigma)/Ad == (Ct-(b4i0-1)*(b4i0+a4i0)/B)];
% eqns = [Ct == (b4i0^2-a4i0^2)+k*(4*D*vt*(b4i0-a4i0)/(sigma^2)),b4i0-1 == (b4i0-a4i0)*2*pi*sigma^2*erf(lz/(sqrt(2)*sigma))*erf(ly/(sqrt(2)*sigma))/Ac,2*b4i0*(1-b4i0)/B+2*(b4i0-a4i0)*(2*b4i0-1)*2*pi*sigma^2*erf(lz/sqrt(2*sigma^2))*erf(ly/sqrt(2*sigma^2))/Ad-2*(b4i0-a4i0)^2*pi*sigma^2*erf(lz/sigma)*erf(ly/sigma)/Ad == (Ct-(b4i0^2-1)/B)];
% eqns = [Ct == (b4i0^2-a4i0^2)+k*(4*D*vt*(b4i0-a4i0)/(sigma^2)),b4i0-1 == (b4i0-a4i0)*2*pi*sigma^2*erf(lz/(sqrt(2)*sigma))*erf(ly/(sqrt(2)*sigma))/Ac,2*b4i0*(1-b4i0)/B+2*(b4i0-a4i0)*(2*b4i0-1)*2*pi*sigma^2*erf(lz/sqrt(2*sigma^2))*erf(ly/sqrt(2*sigma^2))/Ad-2*(b4i0-a4i0)^2*pi*sigma^2*erf(lz/sigma)*erf(ly/sigma)/Ad == (Ct-((0.8)*(b4i0-1)*(b4i0+a4i0)+(0.2)*(b4i0-1)*(b4i0+2*a4i0-1))/B)];

% so = vpasolve(eqns,[a4i0 b4i0 sigma],[0.7 1.1 22]);
so = vpasolve(eqns,[a4i0 b4i0 sigma,vt],[0.6 1.01 18 3.5]);


a4i = double(so.a4i0);
b4i = double(so.b4i0);
sigma = double(so.sigma);
vti = double(so.vt);

n = length(a4i);

for i = 1:n

%     if a4i(i)<=1 && b4i(i)>=1 && a4i(i)>0
    if a4i(i)<=1 && b4i(i)>=1 
        a4i0 = a4i(i);
        b4i0 = b4i(i);
        vt0 = vti(i);
     
    end

end

Sud = k*2*D*vt0*(b4i0-a4i0)/(sigma^2);

sigma = abs(sigma);

end