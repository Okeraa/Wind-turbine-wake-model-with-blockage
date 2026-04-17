% this function calculates x1

function [x1,rss1,a4i01,xnwm1,Sud1,b4i01,sigma1]=near_wake_with_sim_vt(B,Ct,L,tke,D,Uinf,VT,X)


a = (1-sqrt(1-Ct))/2; % calculate the axial induction factor of the turbine

x0 = 2*D;
n = length(X);
X0 = X-x0*ones(n,1);
X0 = abs(X0);
n0 = find(X0 == min(X0));

vt = VT(n0)/Uinf;

for i = 1:20

[a4i01,b4i01,sigma1,Sud1]=general_near_wake_model(1,B,Ct,L,tke,D,vt);

xnwm1 = -(D)*(log(vt*(b4i01-a4i01)/sigma1^2)-log(1*a*(1-a)*(1-B)/D));%new

Xnw1 = X-xnwm1*ones(n,1);
Xnw1 = abs(Xnw1);
nnw1 = find(Xnw1 == min(Xnw1));
vt = VT(nnw1)/Uinf;
end

x1 = xnwm1/D;
rss1 = Sud1;

end