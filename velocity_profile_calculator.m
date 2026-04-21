
% This function calculates the velocity profile along spanwise direction at
% different streamwise locations.

function [UnwCt6259,UmnwCt6259,UmnwGCt6259,UmnwpaCt6259,U200Ct6259,Um200Ct6259,Um200GCt6259,Um200paCt6259] = velocity_profile_calculator(Y,b4i1Ct6259,nsCt6259,sigma4iCt6259,CmCt6259,n200,b4i1GCt6259,nsGCt6259,sigma4iGCt6259,CmGCt6259,CcpCt6259,D,Ct6259,Uinf,xnwB0d1Ct6259Ti10,x200B0d1Ct6259Ti10)

% --------for the propopsed model with simulation eddy viscosity
% at the start of the far wake
bnwCt6259 = b4i1Ct6259(nsCt6259);% get normalised bypass velocity
snwCt6259 = sigma4iCt6259(nsCt6259);% get wake characteristic width
anwCt6259 = 1-CmCt6259(nsCt6259);% get normlised wake centreline velocity
CnwCt6259 = bnwCt6259-anwCt6259;% get normalised wake centreline velocity deficit defined on bypass velocity

% at x=200/5D
b200Ct6259 = b4i1Ct6259(n200);
s200Ct6259 = sigma4iCt6259(n200);
a200Ct6259 = 1-CmCt6259(n200);
C200Ct6259 = b200Ct6259-a200Ct6259;

% --------for the propopsed model with model eddy viscosity

bnwGCt6259 = b4i1GCt6259(nsGCt6259);
snwGCt6259 = sigma4iGCt6259(nsGCt6259);
anwGCt6259 = 1-CmGCt6259(nsGCt6259);
CnwGCt6259 = bnwGCt6259-anwGCt6259;

b200GCt6259 = b4i1GCt6259(n200);
s200GCt6259 = sigma4iGCt6259(n200);
a200GCt6259 = 1-CmGCt6259(n200);
C200GCt6259 = b200GCt6259-a200GCt6259;

% --------for BP model
% at the start of the far wake predicted by the proposed model
anwpaCt6259 = 1-CcpCt6259(nsGCt6259); % get normlised wake centreline velocity 
snwpaCt6259 = D*sqrt(Ct6259/(8*(1-anwpaCt6259^2)));% get wake characteristic width
CnwpaCt6259 = 1-anwpaCt6259;% get normalised wake centreline velocity deficit defined on freestream velocity
% at x=200/5D
a200paCt6259 = 1-CcpCt6259(n200);
s200paCt6259 = D*sqrt(Ct6259/(8*(1-a200paCt6259^2)));
C200paCt6259 = 1-a200paCt6259;

% --------calculate the velocity profile along the spanwise direction
UmnwCt6259 = bnwCt6259*ones(length(Y),1)-CnwCt6259*exp(-Y.^2/(2*snwCt6259^2));
Um200Ct6259 = b200Ct6259*ones(length(Y),1)-C200Ct6259*exp(-Y.^2/(2*s200Ct6259^2));
UmnwGCt6259 = bnwGCt6259*ones(length(Y),1)-CnwGCt6259*exp(-Y.^2/(2*snwGCt6259^2));
Um200GCt6259 = b200GCt6259*ones(length(Y),1)-C200GCt6259*exp(-Y.^2/(2*s200GCt6259^2));
UmnwpaCt6259 = ones(length(Y),1)-CnwpaCt6259*exp(-Y.^2/(2*snwpaCt6259^2));
Um200paCt6259 = ones(length(Y),1)-C200paCt6259*exp(-Y.^2/(2*s200paCt6259^2));
UnwCt6259 = xnwB0d1Ct6259Ti10(:,1)/Uinf;
U200Ct6259 = x200B0d1Ct6259Ti10(:,1)/Uinf;

end