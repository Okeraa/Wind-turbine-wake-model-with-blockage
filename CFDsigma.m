% function y =CFDsigma(x,beta,alpha,D,B,Ct,lz,ly)
% 
% % x is sigma
% 
% Ad = pi*D^2/4;
% 
% y=2*beta*(1-beta)/B+(beta-alpha)*(2*beta-1)*4*pi*x^2*erf(lz/(sqrt(2)*x))*erf(ly/(sqrt(2)*x))/Ad-(beta-alpha)^2*2*pi*x^2*erf(lz/x)*erf(ly/x)/Ad-Ct+(beta-1)*(beta+2*alpha-1)/B;
% 
% end


% solve for the values of sigma and beta using cfd data, via mass and
% momentum conservation
function y =CFDsigma(x,a4i1,D,B,Ct,lz,ly)

% x(1) as b4i1, x(2) as sigma1
Ac = 4*lz*ly;
Ad = pi*D^2/4;

 y(1) = 2*x(1)*(1-x(1))/B+2*(x(1)-a4i1)*(2*x(1)-1)*2*pi*x(2)^2*erf(lz/sqrt(2*x(2)^2))*erf(ly/sqrt(2*x(2)^2))/Ad-2*(x(1)-a4i1)^2*pi*x(2)^2*erf(lz/x(2))*erf(ly/x(2))/Ad-(Ct-(x(1)-1)*(x(1)+2*a4i1-1)/B); 
%  y(1) = 2*x(1)*(1-x(1))/B+2*(x(1)-a4i1)*(2*x(1)-1)*2*pi*x(2)^2*erf(lz/sqrt(2*x(2)^2))*erf(ly/sqrt(2*x(2)^2))/Ad-2*(x(1)-a4i1)^2*pi*x(2)^2*erf(lz/x(2))*erf(ly/x(2))/Ad-(Ct-(x(1)^2-1)/B); 
 y(2) = x(1)*Ac-(x(1)-a4i1)*2*pi*x(2)^2*erf(lz/sqrt(2*x(2)^2))*erf(ly/sqrt(2*x(2)^2))-Ac;

end