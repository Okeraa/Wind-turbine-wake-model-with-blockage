
function y =newfad(x,a4i1,D,B,Ct,Ac,lz,ly)

% x(1) is b4i1
% x(2) is sigma1
% y(1) is momentum conservation
% y(2) is mass conservation

Ad = pi*D^2/4;

 y(1) = 2*x(1)*(1-x(1))/B+2*(x(1)-a4i1)*(2*x(1)-1)*2*pi*x(2)^2*erf(lz/sqrt(2*x(2)^2))*erf(ly/sqrt(2*x(2)^2))/Ad-2*(x(1)-a4i1)^2*pi*x(2)^2*erf(lz/x(2))*erf(ly/x(2))/Ad-(Ct-(x(1)-1)*(x(1)+a4i1)/B); 

 y(2) = x(1)*Ac-(x(1)-a4i1)*2*pi*x(2)^2*erf(lz/sqrt(2*x(2)^2))*erf(ly/sqrt(2*x(2)^2))-Ac;

end
