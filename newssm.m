% calculate a4i1,dp and dCsb at each stage
% shear stress model

function [a4i1,b4i1,sigma1,vt,Ct_eff] = newssm(D,Uinf,VT,Ct,X,xi,a4i,b4i,sigma,ly,lz,tke,L)




A = pi*D^2/4;% area of the tubrine/disk
B = A/(2*ly*2*lz);% blockage ratio

Cx = b4i-a4i;% maximum velocity deficit
Ct_eff = Ct-(b4i-1)*(b4i+2*a4i-1)/B;



l = find(X == xi); % find the position that is calculated

% eddy viscosity model

vt = VT(l);% single value at the starting point

% % ainslie model
% if xi < 5.5
%     F = 0.65+((xi-4.5)/23.32)^(1/3);
% else
%     F = 1;
% end
% 
% k1 = 0.015;% empirical constant
% b = sqrt(7.12)*sigma;
% I0 = (sqrt(2*tke/3)/Uinf);
% ka = 0.5;% Gunn's constant
% l0 = L;
% km = ka*I0*Uinf*l0;% Gunn assuming hub height is 40, z0 is 0.005
% % kapa = 0.4;% von karman constant
% % km = kapa^2*I0;% WindFarmer and OpenWind
% vt = F*(k1*b*Cx*Uinf+km);



dx = X(l+1)-X(l);% caluclate the marching step size

dCmc = (2*vt*Cx*dx)/(Uinf*sigma^2*a4i);% momentum transport coefficient

a4i1 = a4i+dCmc; % marching, correct





Ac = 2*ly*2*lz;
% Ad = pi*D^2/4;% disk area

if Ct-(b4i^2-1)/B > 0
% if Ct-(b4i-1)*(b4i+2*a4i-1)/B > 0


%     syms b4i1 sigma1
%     % just continuity
%     eqns = [2*b4i1*(1-b4i1)/B+2*(b4i1-a4i1)*(2*b4i1-1)*2*pi*sigma1^2*erf(lz/sqrt(2*sigma1^2))*erf(ly/sqrt(2*sigma1^2))/Ad-2*(b4i1-a4i1)^2*pi*sigma1^2*erf(lz/sigma1)*erf(ly/sigma1)/Ad == Ct_eff , b4i1*Ac-(b4i1-a4i1)*2*pi*sigma1^2*erf(lz/sqrt(2*sigma1^2))*erf(ly/sqrt(2*sigma1^2)) == Ac];
%     so = vpasolve(eqns,[b4i1,sigma1],[1.5,40]);




    fun = @(x) newfad0(x,a4i1,D,B,Ac,lz,ly);% x(1) as b4i1, x(2) as sigma1
    x0 = [1.5,40];
    x = fsolve(fun,x0);
    b4i1 = x(1);
    sigma1 = x(2);

else

%     syms b4i1 sigma1
%     % just continuity
% %     eqns = b4i1-1 == (b4i1-a4i1)*2*pi*(((Ct-(b4i1-1)*(b4i1+2*a4i1-1)/B)*D^2/8-b4i1*(1-b4i1)*D^2/(4*B))/(2*(2*b4i1-1)*(b4i1-a4i1)-(b4i1-a4i1)^2))*erf(lz/sqrt(2*(((Ct-(b4i1-1)*(b4i1+2*a4i1-1)/B)*D^2/8-b4i1*(1-b4i1)*D^2/(4*B))/(2*(2*b4i1-1)*(b4i1-a4i1)-(b4i1-a4i1)^2))))^2/Ac;
% %      eqns = b4i1-1 == (b4i1-a4i1)*2*pi*(((Ct-(b4i1^2-1)/B)*D^2/8-b4i1*(1-b4i1)*D^2/(4*B))/(2*(2*b4i1-1)*(b4i1-a4i1)-(b4i1-a4i1)^2))*erf(lz/sqrt(2*(((Ct-(b4i1^2-1)/B)*D^2/8-b4i1*(1-b4i1)*D^2/(4*B))/(2*(2*b4i1-1)*(b4i1-a4i1)-(b4i1-a4i1)^2))))^2/Ac;
%      eqns = [2*b4i1*(1-b4i1)/B+2*(b4i1-a4i1)*(2*b4i1-1)*2*pi*sigma1^2*erf(lz/sqrt(2*sigma1^2))*erf(ly/sqrt(2*sigma1^2))/Ad-2*(b4i1-a4i1)^2*pi*sigma1^2*erf(lz/sigma1)*erf(ly/sigma1)/Ad == (Ct-(b4i1-1)*(b4i1+2*a4i1-1)/B) , b4i1*Ac-(b4i1-a4i1)*2*pi*sigma1^2*erf(lz/sqrt(2*sigma1^2))*erf(ly/sqrt(2*sigma1^2)) == Ac];
%     so = vpasolve(eqns,[b4i1,sigma1],[1.5,40]);



    fun = @(x) newfad(x,a4i1,D,B,Ct,Ac,lz,ly);% x(1) as b4i1, x(2) as sigma1
    x0 = [1.5,40];
    x = fsolve(fun,x0);
    b4i1 = x(1);
    sigma1 = x(2);

end


% b4i1 = so.b4i1;







end