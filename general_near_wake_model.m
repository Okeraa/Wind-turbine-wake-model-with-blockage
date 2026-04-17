% % this model aims to calculate the near-wake condition for any turbine
% conditions
function [a4i0,b4i0,sigma,Sud]=general_near_wake_model(k,B,Ct,L,tke,D,vt)

% ------------model input-------
% B is the blockage ratio
% Ct is the turbine thrust coefficient
% L is the mixing length from the k-epsilon model
% D is the turbine diameter
% vt is the eddy visosty divided by Uinf used at the near-wake position
% -----------model output-------




% I0 = (sqrt(2*tke/3)/Uinf); % calculate turbulence intensity
% Cmu = 0.09;
% vt = Cmu^0.25*L*sqrt(1.5)*I0;% nu t divided by Uinf



lz = D*sqrt(pi/B)/4;
ly = lz;
Ac = 4*lz*ly;
Ad = pi*D^2/4;


syms a4i0 b4i0 sigma
% eqns = [Ct == (b4i0^2-a4i0^2)+k*(4*D*vt*(b4i0-a4i0)/(sigma^2)),b4i0-1 == (b4i0-a4i0)*2*pi*sigma^2*erf(lz/(sqrt(2)*sigma))*erf(ly/(sqrt(2)*sigma))/Ac,2*b4i0*(1-b4i0)/B+2*(b4i0-a4i0)*(2*b4i0-1)*2*pi*sigma^2*erf(lz/sqrt(2*sigma^2))*erf(ly/sqrt(2*sigma^2))/Ad-2*(b4i0-a4i0)^2*pi*sigma^2*erf(lz/sigma)*erf(ly/sigma)/Ad == (Ct-(b4i0-1)*(b4i0+2*a4i0-1)/B)];
eqns = [Ct == (b4i0^2-a4i0^2)+k*(4*D*vt*(b4i0-a4i0)/(sigma^2)),b4i0-1 == (b4i0-a4i0)*2*pi*sigma^2*erf(lz/(sqrt(2)*sigma))*erf(ly/(sqrt(2)*sigma))/Ac,2*b4i0*(1-b4i0)/B+2*(b4i0-a4i0)*(2*b4i0-1)*2*pi*sigma^2*erf(lz/sqrt(2*sigma^2))*erf(ly/sqrt(2*sigma^2))/Ad-2*(b4i0-a4i0)^2*pi*sigma^2*erf(lz/sigma)*erf(ly/sigma)/Ad == (Ct-(b4i0-1)*(b4i0+a4i0)/B)];
% eqns = [Ct == (b4i0^2-a4i0^2)+k*(4*D*vt*(b4i0-a4i0)/(sigma^2)),b4i0-1 == (b4i0-a4i0)*2*pi*sigma^2*erf(lz/(sqrt(2)*sigma))*erf(ly/(sqrt(2)*sigma))/Ac,2*b4i0*(1-b4i0)/B+2*(b4i0-a4i0)*(2*b4i0-1)*2*pi*sigma^2*erf(lz/sqrt(2*sigma^2))*erf(ly/sqrt(2*sigma^2))/Ad-2*(b4i0-a4i0)^2*pi*sigma^2*erf(lz/sigma)*erf(ly/sigma)/Ad == (Ct-(b4i0^2-1)/B)];
% eqns = [Ct == (b4i0^2-a4i0^2)+k*(4*D*vt*(b4i0-a4i0)/(sigma^2)),b4i0-1 == (b4i0-a4i0)*2*pi*sigma^2*erf(lz/(sqrt(2)*sigma))*erf(ly/(sqrt(2)*sigma))/Ac,2*b4i0*(1-b4i0)/B+2*(b4i0-a4i0)*(2*b4i0-1)*2*pi*sigma^2*erf(lz/sqrt(2*sigma^2))*erf(ly/sqrt(2*sigma^2))/Ad-2*(b4i0-a4i0)^2*pi*sigma^2*erf(lz/sigma)*erf(ly/sigma)/Ad == (Ct-((0.8)*(b4i0-1)*(b4i0+a4i0)+(0.2)*(b4i0-1)*(b4i0+2*a4i0-1))/B)];

% so = vpasolve(eqns,[a4i0 b4i0 sigma],[0.7 1.1 22]);
so = vpasolve(eqns,[a4i0 b4i0 sigma],[0.6 1.01 18]);


a4i = double(so.a4i0);
b4i = double(so.b4i0);
sigma = double(so.sigma);

n = length(a4i);

for i = 1:n

%     if a4i(i)<=1 && b4i(i)>=1 && a4i(i)>0
    if a4i(i)<=1 && b4i(i)>=1 
        a4i0 = a4i(i);
        b4i0 = b4i(i);
     
    end

end

Sud = k*2*D*vt*(b4i0-a4i0)/(sigma^2);

sigma = abs(sigma);

end