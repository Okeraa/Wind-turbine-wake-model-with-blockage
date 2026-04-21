% this function calculates the velocity profile at the start of the far
% wake

function [a4i0,b4i0,sigma,Sud]=general_near_wake_model(k,B,Ct,L,tke,D,vt)

% ------------model input-------
% B: the blockage ratio
% Ct: turbine thrust coefficient
% L: mixing length in m
% D: turbine diameter in m
% vt: eddy visosty divided by Uinf, the unit is m
% -----------model output-------
% a4i0: normalised wake centreline velocity at the start of the far wake
% b4i0: normalised bypass velocity at the start of the far wake
% sigma: wake characteristic width/standard deviation of the Gaussian wake
% profile at the start of the far wake
% Sud: normalised streamwise intergration of the divergence of the Reynolds
% shear stresses at the start of the far wake





lz = D*sqrt(pi/B)/4;
ly = lz;
Ac = 4*lz*ly;
Ad = pi*D^2/4;

% solving system of equations
% mass: \int_{A_{c}}UdA=Uinf A_{c}
% momentum: \rho\int_{A_{c}}U(Uinf-U)dA=T-\delta p A_{c}
% energy budget: Ct=\beta^2-\alpha^2+Sud

syms a4i0 b4i0 sigma

eqns = [Ct == (b4i0^2-a4i0^2)+k*(4*D*vt*(b4i0-a4i0)/(sigma^2)),b4i0-1 == (b4i0-a4i0)*2*pi*sigma^2*erf(lz/(sqrt(2)*sigma))*erf(ly/(sqrt(2)*sigma))/Ac,2*b4i0*(1-b4i0)/B+2*(b4i0-a4i0)*(2*b4i0-1)*2*pi*sigma^2*erf(lz/sqrt(2*sigma^2))*erf(ly/sqrt(2*sigma^2))/Ad-2*(b4i0-a4i0)^2*pi*sigma^2*erf(lz/sigma)*erf(ly/sigma)/Ad == (Ct-(b4i0-1)*(b4i0+a4i0)/B)];

so = vpasolve(eqns,[a4i0 b4i0 sigma],[0.6 1.01 18]);


a4i = double(so.a4i0); % get normalised wake centreline velocity
b4i = double(so.b4i0); % get normalised bypass velocity
sigma = double(so.sigma); % get wake characteristic width
n = length(a4i);

for i = 1:n

%     if a4i(i)<=1 && b4i(i)>=1 && a4i(i)>0
    if a4i(i)<=1 && b4i(i)>=1 
        a4i0 = a4i(i);
        b4i0 = b4i(i);
     
    end

end

Sud = k*2*D*vt*(b4i0-a4i0)/(sigma^2); % get normalised energy

sigma = abs(sigma);

end