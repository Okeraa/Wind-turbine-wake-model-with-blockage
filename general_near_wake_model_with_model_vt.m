% % this model aims to calculate the near-wake condition for any turbine
% conditions
function [a4i0,b4i0,sigma,Sud,vt0]=general_near_wake_model_with_model_vt(k,B,Ct,L,tke,D,Uinf)

% ------------model input-------
% k: ratio of ss and rss, set to be one for near wake model
% B: blockage ratio
% Ct: turbine thrust coefficient
% L: mixing length in m
% D: turbine diameter in m
% -----------model output-------
% a4i0: normalised wake centreline velocity at the start of the far wake
% b4i0: normalised bypass velocity at the start of the far wake
% sigma: wake characteristic width/standard deviation of the Gaussian wake
% profile at the start of the far wake
% Sud: normalised streamwise intergration of the divergence of the Reynolds
% shear stresses at the start of the far wake
% vt0: eddy visosty divided by Uinf, the unit is m



I0 = (sqrt(2*tke/3)/Uinf); % calculate turbulence intensity



lz = D*sqrt(pi/B)/4;
ly = lz;
Ac = 4*lz*ly;
Ad = pi*D^2/4;
F = 1.3416; % coefficents in eddy viscosity model
k1 = 0.015; % coefficents in eddy viscosity model
ka = 0.5; % coefficents in eddy viscosity model
l0 = L;
km = ka*I0*l0;% ambient component of the eddy viscosity model


% solving system of equations
% mass: \int_{A_{c}}UdA=Uinf A_{c}
% momentum: \rho\int_{A_{c}}U(Uinf-U)dA=T-\delta p A_{c}
% energy budget: Ct=\beta^2-\alpha^2+Sud
% eddy viscosity model: vt=F(kwi+km), km it the ambient component, kwi is the
% wake induced compoennt


syms a4i0 b4i0 sigma vt

eqns = [vt == F*(k1*(sqrt(7.12)*sigma)*(b4i0-a4i0)+km),Ct == (b4i0^2-a4i0^2)+k*(4*D*vt*(b4i0-a4i0)/(sigma^2)),b4i0-1 == (b4i0-a4i0)*2*pi*sigma^2*erf(lz/(sqrt(2)*sigma))*erf(ly/(sqrt(2)*sigma))/Ac,2*b4i0*(1-b4i0)/B+2*(b4i0-a4i0)*(2*b4i0-1)*2*pi*sigma^2*erf(lz/sqrt(2*sigma^2))*erf(ly/sqrt(2*sigma^2))/Ad-2*(b4i0-a4i0)^2*pi*sigma^2*erf(lz/sigma)*erf(ly/sigma)/Ad == (Ct-(b4i0-1)*(b4i0+a4i0)/B)];

so = vpasolve(eqns,[a4i0 b4i0 sigma,vt],[0.6 1.01 18 3.5]);


a4i = double(so.a4i0); % get normalised wake centreline velocity
b4i = double(so.b4i0); % get normalised bypass velocity
sigma = double(so.sigma); % get wake characteristic width
vti = double(so.vt); % get the model eddy viscosity at the start of the far wake

n = length(a4i);

for i = 1:n

    if a4i(i)<=1 && b4i(i)>=1 
        a4i0 = a4i(i);
        b4i0 = b4i(i);
        vt0 = vti(i);
     
    end

end

Sud = k*2*D*vt0*(b4i0-a4i0)/(sigma^2); % get normalised energy

sigma = abs(sigma);

end