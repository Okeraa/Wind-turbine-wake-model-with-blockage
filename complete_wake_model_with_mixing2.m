% The starting point for this one is at pressure effect = 20% mixing effect

function [b4i1G,sigma4iG,b4i1,sigma4i,Cop,Cm,Ccp,Cca,CmG,ns,nspa,nsG,xnwm,dpdx,Ct_eff,sigmaRANS]=complete_wake_model_with_mixing2(X,VT,U,ly,lz,D,Ct,Uinf,tke,L)

% input parameters
% X: centreline coordinates extracted from the simulation
% VT: centreline turbulent eddy viscosity extracted from the simulation
% U: centreline velocity extracted from the simulation
% ly: half length of the domain size in y direction
% lz: half length of the domain size in z direction
% D: turbine diameter
% Ct: turbine thrust
% Uinf: freestream velocity
% tke: turbulent kinetic energy
% L: mixing length

% output parameters
% b4i1: normalized bypass velocity
% Cop: velocity deficit with respect to freestream from similation
% Cm: velocity deficit with respect to freestream from the proposed model 
% Ccp: velocity deficit with respect to freestream from porte-agel initial
% condtion
% Cca: velocity deficit with respect to freestream from ainlie initial
% condition
% Ccb: velocity deficit with respect to freestream from bastankhah initial
% condition
% ns: X(ns) is the initial condition position calculated by the proposed
% model
% nspa: X(nspa) is the initial condition position calculated by the
% porte-Agel
% model
% nsb: X(nsb) is the initial condition position calculated by the
% bastankhah
% model
% xp: ratio of the pressure gradient to the Reynolds shear stresses at the
% initial condition
% dpdx: streamwise pressure gradient


%% this is where the code starts



B = pi*D^2/(4*2*lz*2*ly); % calculate the blockge ratio
I0 = (sqrt(2*tke/3)/Uinf); % calculate turbulence intensity
a = (1-sqrt(1-Ct))/2; % calculate the axial induction factor of the turbine



%% proposed model

% [a4i0,b4i0,xp,vt0,sigma,S]=near_wake_with_mixing(B,Ct,L,I0,D);
% [a4i0,b4i0,xp,sigma,S]=near_wake_with_mixing(B,Ct,L,I0,D);



% turbulent eddy viscosity model for near wake conditons ainslie model

% % including wake induced turbulence
% F = 1;
% k1 = 0.015;% empirical constant
% b = sqrt(7.12)*sigma;
% Cx = b4i0-a4i0;
% l0 = L;
% ka = 0.5;% Gunn's constant
% km = ka*I0*Uinf*l0;% Gunn assuming hub height is 40, z0 is 0.005
% vt = F*(k1*b*Cx*Uinf+km);

% just background turbulence
% Cmu = 0.09;
% vt0 = Cmu^0.25*L*sqrt(1.5)*Uinf*I0;% nu t divided by Uinf
% vt0 = Cmu^0.25*L*sqrt(1.5)*I0;% nu t divided by Uinf
% vt0 = 0.5*I0*L+0.015*sqrt(7.12)*sigma*(b4i0-a4i0);
% xnwm = -(D*Ct*(1-B)/(4*a*(1-a)))*(log(vt*(b4i0-a4i0)/sigma^2)-log(a*(1-a)*Uinf/D));%old
% xnwm = -(D)*(log(vt0*Uinf*(b4i0-a4i0)/sigma^2)-log(a*(1-a)*Uinf*(1-B)/D));%new
% xnwm = -(D)*(log(S/2)-log(Ct*(1-B)/2));%new
% xnwm =
% -(D)*(log(vt0*(b4i0-a4i0)/sigma^2)-log(a*(1-a)*Uinf*(1-B)/D))-0.5*D;%
% possibly more correct new, but not complete, for xnw more than 2D, so low
% to intermediate turbulence case

% sci = 1+2*B*(1-Ct/2-sqrt(1-Ct))/Ct;% part of new new
% xnwm = -(D/sci)*(log(vt0*(b4i0-a4i0)/sigma^2)-log(sci*a*(1-a)*Uinf*(1-B)/D));%new new
[x1,rss1,a4i0,xnwm,S,b4i0,sigma]=near_wake_with_sim_vt(B,Ct,L,tke,D,Uinf,VT,X);
[x1G,rss1G,a4i0G,xnwmG,SG,b4i0G,sigmaG]=near_wake_with_model_vt(B,Ct,L,tke,D,Uinf);
%% computing initial positions
n = length(X);
%proposed model
Xi = X-xnwm*ones(n,1);% proposed model


Xi = abs(Xi);
ns = find(Xi == min(Xi) );% find the corresponding array location of near wake
% ni = n-ns+1;% This calculates the number of coordinate locations in the far wake region
% other model

% nsG=ns;% with Gunn's model
XiG = X-xnwmG*ones(n,1);% proposed model


XiG = abs(XiG);
nsG = find(XiG == min(XiG) );% find the corresponding array location of near wake
%% data tunning for BP model


alpha = U/Uinf; % tuning data from simulation


sigmaRANS = zeros(n,1);
for i = ns:n
% solve for the value of sigma using centreline velocity from the
% simulation, mass and momentum conservation
    fun = @(x) CFDsigma(x,alpha(i),D,B,Ct,lz,ly);% x(1) as b4i1, x(2) as sigma1
    x0 = [1.1 15];
    x = fsolve(fun,x0);
    sigmaRANS(i) = x(2);% record the value of sigma calculated using simulation centreline velocity
end
%% Initial condition arrays
a4i1 = zeros(length(X),1); % centreline velocity normalized by U_{\infty}
b4i1 = zeros(length(X),1);% bypass velocity normalized by U_{\infty}
sigma4i = zeros(length(X),1);% wake characteristic width, standard deviation of the gaussian profile

Ct_eff = zeros(length(X),1);
vt = zeros(length(X),1);

% with Gunn's model
a4i1G = zeros(length(X),1); % centreline velocity normalized by U_{\infty}
b4i1G = zeros(length(X),1);% bypass velocity normalized by U_{\infty}
sigma4iG = zeros(length(X),1);% wake characteristic width, standard deviation of the gaussian profile

Ct_effG = zeros(length(X),1);
vtG = zeros(length(X),1);



%% initial values


a4i1(ns) = a4i0;
b4i1(ns) = b4i0;
sigma4i(ns) = sigma;

a4i1G(nsG) = a4i0G;
b4i1G(nsG) = b4i0G;
sigma4iG(nsG) = sigmaG;


for i = ns:length(X)-1

    xi = X(i);% marching ing ing ing
  
    [a4i1(i+1),b4i1(i+1),sigma4i(i+1),vt(i+1),Ct_eff(i+1)] = newssm(D,Uinf,VT,Ct,X,xi,a4i1(i),b4i1(i),sigma4i(i),ly,lz,tke,L);


end

for i = nsG:length(X)-1

    xi = X(i);% marching ing ing ing
  
    [a4i1G(i+1),b4i1G(i+1),sigma4iG(i+1),vtG(i+1),Ct_effG(i+1)] = newssmGunnVt(D,Uinf,Ct,X,xi,a4i1G(i),b4i1G(i),sigma4iG(i),ly,lz,tke,L);


end

%other model

%% near wake length, conventional model



% still conventional stuff
% (Porte-Agel and Bastankhah, 2014) A new analytical model for wind-turbine
% wakes


% beta = 0.5*(1+sqrt(1-Ct))/sqrt(1-Ct);
% eps = 0.2*sqrt(beta);
xk = [ones(length(X(ns:end)),1) X(ns:end)]; % array set up for tuning for BP model
% kb = xk\sigma4i;
kb = xk\sigmaRANS(ns:end); % data linear fitting
% kw = kb(2); % gradeint
% eps = kb(1)/D; % intersection with x axis.

% original BP model

beta = 0.5*(1+sqrt(1-Ct))/sqrt(1-Ct);
eps = 0.25*beta;% equivalent to frandsen
% eps = 0.2*beta;% empirical in 2014 paper
kw = 0.003678+0.3837*I0;% Ali 2024 appendix
% kw = 8*(vt0/(Uinf*D))*(1-a4i0)*sigma/(Ct*D);%*I0*0.31;
% eps = sigma/D-kw*xnwm/D;% sigma is the wake width at x_stage_III, but eps should be taken at x=0(disk)

sigma0 = (eps*D+kw*80);% wake width at x = 2D
Cx0 = 1-sqrt(1-Ct/(8*sigma0^2/D^2)); % velocity deficit at x = 2D
xbast = (sqrt(Ct/8)-eps)*D/kw;% starting point for bastankhah cumulative wake model


Xipa = X-80*ones(n,1);% porte-Agel and ainslie 3D
Xib = X-xbast*ones(n,1);% bastankah cumulative model, depends on wake expansion and initial wake width

Xipa = abs(Xipa);
nspa = find(Xipa == min(Xipa) );% find the corresponding array location of near wake
nipa = n-nspa+1;% This calculates the number of coordinate locations in the far wake region

Xib = abs(Xib);
nsb = find(Xib == min(Xib) );% find the corresponding array location of near wake
nib = n-nsb+1;% This calculates the number of coordinate locations in the far wake region

% solution array
uci1p = zeros(length(X),1);% centreline velocity normlized by U_{\infty}, I think. Prepared for the simple solution model proposed by anderson
rcp = zeros(length(X),1);
ducip = zeros(length(X),1);% I can;t remember this , check SimpleSolution function for reference
vtssp = zeros(length(X),1);

uci1a = zeros(length(X),1);% centreline velocity normlized by U_{\infty}, I think. Prepared for the simple solution model proposed by anderson
rca = zeros(length(X),1);
ducia = zeros(length(X),1);% I can;t remember this , check SimpleSolution function for reference
vtssa = zeros(length(X),1);

uci1b = zeros(length(X),1);% centreline velocity normlized by U_{\infty}, I think. Prepared for the simple solution model proposed by anderson
rcb = zeros(length(X),1);
ducib = zeros(length(X),1);% I can;t remember this , check SimpleSolution function for reference
vtssb = zeros(length(X),1);


% initial values
uci1a(nspa) = 1-(Ct-0.05-(16*Ct-0.5)*I0/1000);% Ainslie, they start at fixed 2D;% same starting point as the unblocked model
uci1b(nsb) = 1-2*a;% bastankhah, cumulative wake paper
uci1p(nspa)=1-Cx0;% porteAgel 2014, start at 2D for the above setting







%Porte-Agel
for i = nspa:length(X)-1

    xi = X(i);% marching ing ing ing
    rcp(i+1) = kw*xi+eps*D;
    uci1p(i+1) = sqrt(1-Ct/(8*rcp(i+1)^2/D^2));
%     [uci1p(i+1),ducip(i+1),rcp(i+1),vtssp(i+1)] = SimpleSolution(Uinf,VT,Ct,X,xi,uci1p(i),D,tke,L);

end

for i = nspa:length(X)-1

    xi = X(i);% marching ing ing ing
    [uci1a(i+1),ducia(i+1),rca(i+1),vtssa(i+1)] = SimpleSolution(Uinf,VT,Ct,X,xi,uci1a(i),D,tke,L);

end

for i = nsb:length(X)-1

    xi = X(i);% marching ing ing ing
    [uci1b(i+1),ducib(i+1),rcb(i+1),vtssb(i+1)] = SimpleSolution(Uinf,VT,Ct,X,xi,uci1b(i),D,tke,L);
    

end

Cop = ones(length(U),1)-U/Uinf;% simulation

Cm = 1-a4i1;% my model solution with CFD vt
CmG = 1-a4i1G;% my model solution with Gunn's model vt
Ccp = 1-uci1p;% linear expansion, porte agel initial condition
Cca = 1-uci1a;% simple solution to Ainslie model, ainslie initial condition
Ccb = 1-uci1b;% simple solution to Ainslie model, bastankhah initial condition


ui = Uinf.*(1-a.*(1+(2.*X./D).*(1+(2.*X./D).^2).^(-0.5))); 
dudx = -Uinf.*(2.*a./D).*(1+(2.*X./D).^2).^(-0.5)+Uinf.*(8.*a.*X.^2./D.^3).*(1+(2.*X./D).^2).^(-1.5);
du2dx = 2.*ui.*dudx;% this way of calculation still needs to be verified
dpdx = -0.5.*du2dx;% not conserved form, then I think it is bernoulli


end

%% plot for testing code


% % %        plot(X(ns:end)/D,Cop(ns:end),'color',[0.8,0.16,0.24],'LineWidth',2.0,'LineStyle','--');
% %        plot(X/D,Cop,'color',[0.8,0.16,0.24],'LineWidth',2.0,'LineStyle','--');
% %         hold
% %         plot(X(ns:end)/D,Cm,'color',[0.8,0.6,0.6],'LineWidth',2.0);
% %         plot(X(nspa:end)/D,Ccp,'color',[0.8,0.6,0.9],'LineWidth',2.0,'LineStyle','--');
% % %         plot(X/D,betaB20L10/Uinf,'color',[0.8,0.6,0.9],'LineWidth',2.0,'LineStyle','--');
% %         plot(X(nspa:end)/D,Cca,'color',[0.225,0.43,0.8],'LineWidth',2.0,'LineStyle','--');
% %         plot((X(ns:end)+0)/D,CmG,'color',[0.6,0.8,1],'LineWidth',2.0,'LineStyle','--');
% %         ylim([-0.01,0.5]);
% %         legend('simulation','model with vt input','porte-agel, 2014','Ainslie','model with gunn vt','Fontsize',14);
% %         xlabel('$x/D$','fontsize',14,'interpreter','latex');
% %         ylabel('$\Delta U/U_{\infty}$','fontsize',14,'interpreter','latex');
% %         grid on; 
% %         title(['$B=5\% Low\%$ m'],'fontsize',14,'interpreter','latex');
% % % 
% % % 
% % % %         plot(X(ns:end)/D,sigma4i,'color',[0.8,0.6,0.6],'LineWidth',2.0);
% %         plot(X(165:end)/D,sigmaRANS/D,'color',[0.8,0.6,0.6],'LineWidth',2.0);
% %         hold
% %         plot(X(166:end)/D,rcp(2:end)/D,'color',[0.8,0.6,0.9],'LineWidth',2.0,'LineStyle','--');
% % 
% %         legend('Simulation','BP model','Fontsize',14,'interpreter','latex');
% % 
% % X0d1Ti10 = X;
% % sigmaRANS0d1Ti10 = sigmaRANS;
% % rcp0d1 = rcp;
% % 
% % X20Ti10 = X;
% % sigmaRANS20Ti10 = sigmaRANS;
% % rcp20Ti10 = rcp;
% % 
% % 
% % X5Ti0d1 = X;
% % sigmaRANS5Ti0d1 = sigmaRANS;
% % rcp5Ti0d1 = rcp;
% 
% 
% % X5Ti10 = X;
% % sigmaRANS5Ti10 = sigmaRANS;
% % rcp5Ti10 = rcp;
% % 
% figure('Name'," Tunning for the BP model");
% 
%  subplot(2,3,1);
% 
%         plot(X5Ti0d1(165:end)/D,sigmaRANS5Ti0d1/D,'color',[0.812,0.684,0.508],'LineWidth',2.0);
%         hold
%         plot(X5Ti0d1(166:end)/D,rcp5Ti0d1(2:end)/D,'color',[0.964,0.668,0.724],'LineWidth',2.0,'LineStyle','--');
% 
%         legend('Simulation','Linear approximation','Fontsize',14,'interpreter','latex');
%         xlabel('$x/D$','fontsize',14,'interpreter','latex');
%         ylabel('$\sigma/D$','fontsize',14,'interpreter','latex');
%         grid on; 
%         title(['$B=5\%,\hspace{0.2cm}Ti=0.1\%$'],'fontsize',14,'interpreter','latex');
% 
% 
%  subplot(2,3,2);
% 
%         plot(X5Ti10(165:end)/D,sigmaRANS5Ti10/D,'color',[0.812,0.684,0.508],'LineWidth',2.0);
%         hold
%         plot(X5Ti10(166:end)/D,rcp5Ti10(2:end)/D,'color',[0.964,0.668,0.724],'LineWidth',2.0,'LineStyle','--');
% 
%         legend('Simulation','Linear approximation','Fontsize',14,'interpreter','latex');
%         xlabel('$x/D$','fontsize',14,'interpreter','latex');
%         ylabel('$\sigma/D$','fontsize',14,'interpreter','latex');
%         grid on; 
%         title(['$B=5\%,\hspace{0.2cm}Ti=10\%$'],'fontsize',14,'interpreter','latex');
% 
%         subplot(2,3,4);
% %         plot(UstageIIIB5Ti1L10(:,2)/D,UstageIIIB5Ti1L10(:,1)/Uinf,'color',[0.812,0.684,0.508],'LineWidth',2.0,'LineStyle','-');
% %         hold
% %         plot(UstageIIIB5Ti1L10(:,2)/D,U5Ti1L10,'color',[0.852,0.328,0.472],'LineWidth',2.0,'LineStyle','-.');
% %         plot(UstageIIIB5Ti1L10(:,2)/D,UG5Ti1L10,'color',[0.324,0.528,0.712],'LineWidth',2.0,'LineStyle','--');
% 
% %         ylim([0,1.5]);
% %         xlim([0.5,1.5]);
% 
% 
% 
%         plot(X0d1Ti10(165:end)/D,sigmaRANS0d1Ti10/D,'color',[0.812,0.684,0.508],'LineWidth',2.0);
%         hold
%         plot(X0d1Ti10(166:end)/D,rcp0d1(2:end)/D,'color',[0.964,0.668,0.724],'LineWidth',2.0,'LineStyle','--');
% 
%         legend('Simulation','Linear approximation','Fontsize',14,'interpreter','latex');
%         xlabel('$x/D$','fontsize',14,'interpreter','latex');
%         ylabel('$\sigma/D$','fontsize',14,'interpreter','latex');
%         grid on; 
%         title(['$B=0.1\%,\hspace{0.2cm}Ti=10\%$'],'fontsize',14,'interpreter','latex');
% 
% 
% 
%         subplot(2,3,5);
% 
%         plot(X20Ti10(165:end)/D,sigmaRANS20Ti10/D,'color',[0.812,0.684,0.508],'LineWidth',2.0);
%         hold
%         plot(X20Ti10(166:end)/D,rcp20Ti10(2:end)/D,'color',[0.964,0.668,0.724],'LineWidth',2.0,'LineStyle','--');
% 
%         legend('Simulation','Linear approximation','Fontsize',14,'interpreter','latex');
%         xlabel('$x/D$','fontsize',14,'interpreter','latex');
%         ylabel('$\sigma/D$','fontsize',14,'interpreter','latex');
%         grid on; 
%         title(['$B=20\%,\hspace{0.2cm}Ti=10\%$'],'fontsize',14,'interpreter','latex');