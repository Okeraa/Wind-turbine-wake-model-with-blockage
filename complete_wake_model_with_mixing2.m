% This function caculates the wake centreline velocity deficit predicted by
% various wake models and RANS simulation


% input parameters
% X: centreline coordinates extracted from the simulation in m
% VT: centreline turbulent eddy viscosity extracted from the simulation in
% m^2/s
% U: centreline velocity extracted from the simulation in m/s
% ly: half length of the domain size in y direction in m
% lz: half length of the domain size in z direction in m
% D: turbine diameter in m
% Ct: turbine thrust
% Uinf: freestream velocity in m/s
% tke: turbulent kinetic energy in m^2/s^2
% L: mixing length in m

% b4i1G: normalised bypass velocity predicted by the proposed new model with eddy
% viscosity model suggested by Gunn
% sigma4iG: wake characteristic width/standard deviation of the Gaussian 
% profile predicted by the proposed new model with eddy viscosity model
% suggested by Gunn in m
% b4i1: normalised bypass velocity predicted by the proposed new model with eddy
% viscosity extracted from the simulations
% sigma4i: wake characteristic width/standard deviation of the Gaussian
% profile predicted by the proposed new model with eddy viscosity extracted
% from the simulations in m
% Cop: normalised wake centreline velocity deficit extratced from the simulations
% Cm: normalised wake centreline velocity deficit predicted by the proposed new model with eddy viscosity extracted from the simulations
% Ccp: normalised wake centreline velocity deficit predicted by the BP model
% CmG: normalised wake centreline velocity deficit predicted by the proposed new model with eddy viscosity model suggested by Gunn
% ns: position of starting point of the proposed new wake model with
% vt_{sim} in the array X
% nsps: position of starting point of the BP model in the array X
% nsG: position of starting point of the proposed new wake model with
% vt_{model} in the array X
% dpdx: analytical pressure gradient along streamwise direction
% calculated by the vortex sheet theory in m^2/s^2
% Ct_eff: Ct-\delta p A_{c}/(0.5 \rho Uinf^2 Ad)
% sigmaRANS: wake characteristic width/standard deviation of the Gaussian
% profile calculated using the momentum conservation and the wake
% centreline velocity deficit extracted from the simulations in m

function [b4i1G,sigma4iG,b4i1,sigma4i,Cop,Cm,Ccp,CmG,ns,nspa,nsG,xnwm,dpdx,Ct_eff,sigmaRANS]=complete_wake_model_with_mixing2(X,VT,U,ly,lz,D,Ct,Uinf,tke,L)




B = pi*D^2/(4*2*lz*2*ly); % calculate the blockge ratio
I0 = (sqrt(2*tke/3)/Uinf); % calculate turbulence intensity
a = (1-sqrt(1-Ct))/2; % calculate the axial induction factor of the turbine

% calculate the position and the wake profile at the start of the far wake
[x1,rss1,a4i0,xnwm,S,b4i0,sigma]=near_wake_with_sim_vt(B,Ct,L,tke,D,Uinf,VT,X); % using simulation eddy viscosity vt_{sim}
[x1G,rss1G,a4i0G,xnwmG,SG,b4i0G,sigmaG]=near_wake_with_model_vt(B,Ct,L,tke,D,Uinf);% using model eddy viscosity suggested by Gunn vt_{model}


% ----------------------computing initial positions
n = length(X);
% proposed model with simulation eddy viscosity
Xi = X-xnwm*ones(n,1);
Xi = abs(Xi);
ns = find(Xi == min(Xi) );% find the corresponding array location of the start of the far wake
% proposed model with Gunn's eddy viscosity
XiG = X-xnwmG*ones(n,1);% proposed model
XiG = abs(XiG);
nsG = find(XiG == min(XiG) );% find the corresponding array location of the start of the far wake

% -------------------get simulation wake characteristic width
% this part is not required for the model, written for alternative verification
% approach


alpha = U/Uinf; % tuning data from simulation

sigmaRANS = zeros(n,1);
for i = ns:n
% solve for the value of sigma using centreline velocity from the
% simulation, mass and momentum conservation
    fun = @(x) CFDsigma(x,alpha(i),D,B,Ct,lz,ly);% x(1) as b4i1, x(2) as sigma1
    x0 = [1.1 15];
    x = fsolve(fun,x0);
    sigmaRANS(i) = x(2);% record the value of sigma calculated using simulation centreline velocity
end
%------------setting initial condition arrays

% for proposed model with simulation eddy viscosity
a4i1 = zeros(length(X),1); % centreline velocity normalized by U_{\infty}
b4i1 = zeros(length(X),1);% bypass velocity normalized by U_{\infty}
sigma4i = zeros(length(X),1);% wake characteristic width, standard deviation of the gaussian profile
Ct_eff = zeros(length(X),1);
vt = zeros(length(X),1);

% for proposed model with Gunn's eddy viscosity
a4i1G = zeros(length(X),1); % centreline velocity normalized by U_{\infty}
b4i1G = zeros(length(X),1);% bypass velocity normalized by U_{\infty}
sigma4iG = zeros(length(X),1);% wake characteristic width, standard deviation of the gaussian profile
Ct_effG = zeros(length(X),1);
vtG = zeros(length(X),1);



% assigning values at the start of the far wake

% for proposed model with simulation eddy viscosity
a4i1(ns) = a4i0;
b4i1(ns) = b4i0;
sigma4i(ns) = sigma;

% for proposed model with Gunn's eddy viscosity
a4i1G(nsG) = a4i0G;
b4i1G(nsG) = b4i0G;
sigma4iG(nsG) = sigmaG;

% --------------calculate the far wake centreline velocity
% start from the start of the far wake and loop over the entire far wake
% region

% for proposed model with simulation eddy viscosity
for i = ns:length(X)-1

    xi = X(i);% marching ing ing ing
  
    [a4i1(i+1),b4i1(i+1),sigma4i(i+1),vt(i+1),Ct_eff(i+1)] = newssm(D,Uinf,VT,Ct,X,xi,a4i1(i),b4i1(i),sigma4i(i),ly,lz,tke,L);

end


% for proposed model with Gunn's eddy viscosity
for i = nsG:length(X)-1

    xi = X(i);% marching ing ing ing
  
    [a4i1G(i+1),b4i1G(i+1),sigma4iG(i+1),vtG(i+1),Ct_effG(i+1)] = newssmGunnVt(D,Uinf,Ct,X,xi,a4i1G(i),b4i1G(i),sigma4iG(i),ly,lz,tke,L);


end



%% BP model

% % get wake expansion ratio using simulation wake charactristic width
% % (not used)
% 
% xk = [ones(length(X(ns:end)),1) X(ns:end)]; % array set up for tuning for BP model
% kb = xk\sigmaRANS(ns:end); % data linear fitting


% BP model
% starting position at x=2D

beta = 0.5*(1+sqrt(1-Ct))/sqrt(1-Ct);
eps = 0.25*beta;% equivalent to frandsen
kw = 0.003678+0.3837*I0;% Ali 2024 appendix
sigma0 = (eps*D+kw*80);% wake width at x = 2D
Cx0 = 1-sqrt(1-Ct/(8*sigma0^2/D^2)); % velocity deficit at x = 2D


% for BP model, finds the location of the start of the far wake in array X
Xipa = X-80*ones(n,1);% porte-Agel and ainslie 3D
Xipa = abs(Xipa);
nspa = find(Xipa == min(Xipa) );% find the corresponding array location of near wake


% solution array
uci1p = zeros(length(X),1);% centreline velocity normlized by U_{\infty}, I think. Prepared for the simple solution model proposed by anderson
rcp = zeros(length(X),1);% wake characteristic width in m


% initial value
uci1p(nspa)=1-Cx0;% porteAgel 2014, start at 2D for the above setting


%Porte-Agel
for i = nspa:length(X)-1

    xi = X(i);% marching ing ing ing
    rcp(i+1) = kw*xi+eps*D;
    uci1p(i+1) = sqrt(1-Ct/(8*rcp(i+1)^2/D^2));

end
%% get normalised wake centreline velocity deificts


Cop = ones(length(U),1)-U/Uinf;% normalised simulation wake centreline velocity deficit
Cm = 1-a4i1;% my model solution with CFD vt
CmG = 1-a4i1G;% my model solution with Gunn's model vt
Ccp = 1-uci1p;% linear expansion, porte agel initial condition


% calculate pressure gradient using the vortex sheet theory
ui = Uinf.*(1-a.*(1+(2.*X./D).*(1+(2.*X./D).^2).^(-0.5))); 
dudx = -Uinf.*(2.*a./D).*(1+(2.*X./D).^2).^(-0.5)+Uinf.*(8.*a.*X.^2./D.^3).*(1+(2.*X./D).^2).^(-1.5);
du2dx = 2.*ui.*dudx;
dpdx = -0.5.*du2dx; 


end

