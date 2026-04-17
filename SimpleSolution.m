function [uci1,duci,sigma,vt] = SimpleSolution(Uinf,VT,Ct,X,xi,uci,D,tke,L)
Cx = 1-uci;
 sigma = D*sqrt(Ct/(8*Cx*(2-Cx)));
 
l = find(X == xi);


 % eddy viscosity model

% vt = VT(l)/(Uinf*D);% axial data
% % vt = 2;% approximate constant

% ainslie model
if xi < 5.5
    F = 0.65+((xi-4.5)/23.32)^(1/3);
else
    F = 1;
end
% Cx = b4i1(1)-a4i1(1);
% sigma = sqrt(((D^2*Ct/8)-(4*b4i1(1)*(1-b4i1(1))*ly*lz/pi))/(2*(2*b4i1(1)-1)*Cx-Cx^2));% blocked version
k1 = 0.015;% empirical constant
b = sqrt(7.12)*sigma;
kapa = 0.4;% von karman constant
zh = 40;% hub height
z0lo = 0.005;% ground surface roughness without turbine
sx = 25;
sy = 2*55/D;
Cft = pi*Ct/(4*sx*sy);
% z0 = zh*exp(-kapa/(sqrt(0.5*Cft+(kapa/log(zh/z0lo))^2)));% Frandsen's formula
z0 = 1;% test
% km = Uinf*D*kapa^2/log(zh/z0);% Ainslie, assuming hub height is 70, z0 is 0.005
I0 = (sqrt(2*tke/3)/Uinf);
ka = 0.5;% Gunn's constant
% l0 = kapa*zh;
l0 = kapa*L;
km = ka*I0*Uinf*l0;% Gunn assuming hub height is 40, z0 is 0.005
% km = kapa^2*I0;% WindFarmer and OpenWind
vt = F*(k1*b*Cx*Uinf+km)/(Uinf*D);



dx = (X(l+1)-X(l))/D;

duci = 16*vt*(uci^3-uci^2-uci+1)*dx/(uci*Ct);

uci1 = uci+duci;




end