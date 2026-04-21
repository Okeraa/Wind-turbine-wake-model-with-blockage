% this function calculates the position and the wake profile at the start
% of the far wake using the proposed near wake model. The eddy viscosity
% is modelled using Gunn's model.

% input:
% B: blockage ratio
% Ct: thrust coefficient
% L: mixing length in m
% tke: turbulent kinetic energy in m^2/s^2
% D: turbine diameter in m
% Uinf: freestream velocity in m/s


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



function [x1,rss1,a4i01,xnwm1,Sud1,b4i01,sigma1]=near_wake_with_model_vt(B,Ct,L,tke,D,Uinf)


a = (1-sqrt(1-Ct))/2; % calculate the axial induction factor of the turbine


% calculate the velocity profile at the start of the far wake
[a4i01,b4i01,sigma1,Sud1,vt]=general_near_wake_model_with_model_vt(1,B,Ct,L,tke,D,Uinf);

% calculated the streamwise position of the start of the far wake
xnwm1 = -(D)*(log(vt*(b4i01-a4i01)/sigma1^2)-log(1*a*(1-a)*(1-B)/D));%new


x1 = xnwm1/D;
rss1 = Sud1;

end