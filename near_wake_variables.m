% this script calculates the streamwise intergration of rss, the difference between rss and
% the pressure gradient and the analytical curve that predicts the
% intersection point

% input:
% rss: divergence of the Reynolds shear stresses in N/kg
% X: streamiwse coordinates extracted from the simulation in meters
% D: turbine diamter in meters
% Ct: thrust coefficient of the turbine
% Uinf: freestream velocity in m/s
% B: blockage ratio
% k: ratio of ss and rss, set to be one for near wake model

%output:
% ss: streamwise integration of rss
% S: analytical soution


function [ss,S] = near_wake_variables(rss,X,D,Ct,Uinf,B,k)


rss = rss*D/(Uinf^2);% nondimensionalise


n = length(rss);
ss = zeros(n,1);
S = zeros(n,1);


for i = 1:n
        S(i)=(1*(1-B)*Ct/2)*exp(-X(i)/(k*D)); % analytical model
end

ss(1) = rss(1);

for i =1:n-1

    ss(i+1)=ss(i)+rss(i)*(X(i+1)-X(i))/D; % cummulative energy transport

end



end
