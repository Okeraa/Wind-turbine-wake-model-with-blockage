
function y =newfad(x,a4i1,D,B,Ct,Ac,lz,ly)

% x(1) as b4i1, x(2) as sigma1

Ad = pi*D^2/4;
%  y(1) = 2*x(1)*(1-x(1))/B+2*(x(1)-a4i1)*(2*x(1)-1)*2*pi*x(2)^2*erf(lz/sqrt(2*x(2)^2))*erf(ly/sqrt(2*x(2)^2))/Ad-2*(x(1)-a4i1)^2*pi*x(2)^2*erf(lz/x(2))*erf(ly/x(2))/Ad-(Ct-(x(1)-1)*(x(1)+2*a4i1-1)/B);
 y(1) = 2*x(1)*(1-x(1))/B+2*(x(1)-a4i1)*(2*x(1)-1)*2*pi*x(2)^2*erf(lz/sqrt(2*x(2)^2))*erf(ly/sqrt(2*x(2)^2))/Ad-2*(x(1)-a4i1)^2*pi*x(2)^2*erf(lz/x(2))*erf(ly/x(2))/Ad-(Ct-(x(1)-1)*(x(1)+a4i1)/B); 
%  y(1) = 2*x(1)*(1-x(1))/B+2*(x(1)-a4i1)*(2*x(1)-1)*2*pi*x(2)^2*erf(lz/sqrt(2*x(2)^2))*erf(ly/sqrt(2*x(2)^2))/Ad-2*(x(1)-a4i1)^2*pi*x(2)^2*erf(lz/x(2))*erf(ly/x(2))/Ad-(Ct-(x(1)^2-1)/B); 
 y(2) = x(1)*Ac-(x(1)-a4i1)*2*pi*x(2)^2*erf(lz/sqrt(2*x(2)^2))*erf(ly/sqrt(2*x(2)^2))-Ac;

end
