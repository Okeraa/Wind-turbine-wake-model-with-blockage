% this function calculates the position and the wake profile at the start
% of the far wake using the proposed near wake model. The eddy viscosity
% comes from simulation results.

% input:
% B: blockage ratio
% Ct: thrust coefficient
% L: mixing length in m
% tke: turbulent kinetic energy in m^2/s^2
% D: turbine diameter in m
% Uinf: freestream velocity in m/s
% VT: eddy viscosity from simulation in m^2/s^2
% X: streamiwse positions along the wake centreline extratced from simulation in m

% output:
% x1: normalised streamwise position of the start of the far wake
% rss1: normalised divergence of the Reynolds shear stresses at the start of the far
% wake
% a4i01: normalised centreline velocity at the start of the far wake
% xnwm1: streamwise position of the start of the far wake in m
% Sud1: streamwise intergration of the nomalised divergence of the Reynodls
% shear stresses at the start of the far wake
% b4i01: normlised bypass velocity at the start of the far wake
% sigma1: wake characteristic width/standard deviation of the Gaussian wake
% profile at the start of the far wake in m


function [x1,rss1,a4i01,xnwm1,Sud1,b4i01,sigma1]=near_wake_with_sim_vt(B,Ct,L,tke,D,Uinf,VT,X)


a = (1-sqrt(1-Ct))/2; % calculate the axial induction factor of the turbine

x0 = 2*D; % initial guess of the position of the start of the far wake 

% find the corresponding eddy vicosity at initially guessed start of the far wake
n = length(X);
X0 = X-x0*ones(n,1);
X0 = abs(X0);
n0 = find(X0 == min(X0));
vt = VT(n0)/Uinf;

% loop to get the final simulation eddy viscocisty at the start of the far
% wake predicted by the wake model

for i = 1:20
% calculate the velocity profile at the start of the far wake
[a4i01,b4i01,sigma1,Sud1]=general_near_wake_model(1,B,Ct,L,tke,D,vt);

% calculated the streamwise position of the start of the far wake
xnwm1 = -(D)*(log(vt*(b4i01-a4i01)/sigma1^2)-log(1*a*(1-a)*(1-B)/D));

% get the updated eddy viscosity from the simulation results
Xnw1 = X-xnwm1*ones(n,1);
Xnw1 = abs(Xnw1);
nnw1 = find(Xnw1 == min(Xnw1));
vt = VT(nnw1)/Uinf;

end

x1 = xnwm1/D;
rss1 = Sud1;

end