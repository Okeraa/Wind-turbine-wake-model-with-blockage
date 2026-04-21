% this function calculates the velocity profile at the selected far wake
% posiiton using a marching approach. It wakes the velocity profile at the
% inlet of the control volume, calculates the divergence of the Reynolds
% shear stresses, calculates the wake centreline velocity and profile at
% the outlet of the control volume


% input:
% D: tubrine diameter in m
% Uinf: freestream velocity in m/s
% Ct: thrust coefficient
% X: streamwise coordinates from the simulation along wake centreline in m
% xi: position of the inlet of the control volume in m
% a4i: normalised wake centreline velocity at the inlet of the control
% volume
% b4i: normalised wake centreline velocity at the inlet of the control
% volume
% sigma: wake characteristic width of the Gaussian wake profile at the inlet of the control
% volume in m
% ly: half length of the domain size in y direction in m
% lz: half length of the domain size in z direction in m
% tke: turbulent kinetic energy in m^2/s^2
% L: mixing length in m

% output:
% a4i1: normalised wake centreline velocity at the outlet of the control
% volume
% b4i1: normalised wake centreline velocity at the outlet of the control
% volume
% sigma1: wake characteristic width of the Gaussian wake profile at the outlet of the control
% volumein m
% vt: eddy viscosity at the inlet of the control volume in m^2/s
% Ct_eff: Ct-\delta p A_{c}/(0.5 \rho Uinf^2 Ad)

function [a4i1,b4i1,sigma1,vt,Ct_eff] = newssmGunnVt(D,Uinf,Ct,X,xi,a4i,b4i,sigma,ly,lz,tke,L)




A = pi*D^2/4;% area of the tubrine/disk
B = A/(2*ly*2*lz);% blockage ratio

Cx = b4i-a4i;% maximum velocity deficit
Ct_eff = Ct-(b4i-1)*(b4i+a4i)/B;



l = find(X == xi); % find the position that is calculated


F = 1.3416;
k1 = 0.015;% empirical constant
b = sqrt(7.12)*sigma;
I0 = (sqrt(2*tke/3)/Uinf);
ka = 0.5;% Gunn's constant
l0 = L;
km = ka*I0*Uinf*l0;% Gunn assuming hub height is 40, z0 is 0.005

% Gunn's model of eddy viscosity
vt = F*(k1*b*Cx*Uinf+km);



dx = X(l+1)-X(l);% caluclate the marching step size

dCmc = (2*vt*Cx*dx)/(Uinf*sigma^2*a4i);% marching

a4i1 = a4i+dCmc; % centreline velocity at the outlet of the control volume





Ac = 2*ly*2*lz;

% calculate bypass velocity and wake characteristic width at the outlet of
% the control volume

if Ct-(b4i^2-1)/B > 0  % for far far wake where the wake almost recovers



    fun = @(x) newfad0(x,a4i1,D,B,Ac,lz,ly);% x(1) as b4i1, x(2) as sigma1
    x0 = [1.5,40];
    x = fsolve(fun,x0);
    b4i1 = x(1);
    sigma1 = x(2);

else


    fun = @(x) newfad(x,a4i1,D,B,Ct,Ac,lz,ly);% x(1) as b4i1, x(2) as sigma1
    x0 = [1.5,40];
    x = fsolve(fun,x0);
    b4i1 = x(1);
    sigma1 = x(2);

end



end