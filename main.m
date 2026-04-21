% This is the main script for the wake model with blockage
% The script contains sections in the following order:
% 1. Data loading & turbine parameters and flow conditions
% 2. Examination of the validity of self-similar Gaussian profile
% 3. Examination the validity of the near wake model
% 4. Verification of the proposed model by simulation wake centreline veloicty and comparison with other wake models
% 5. Examination of the velocity profile at different downstream locations

% ----------1. data loading & turbine parameters and flow conditions

%-----simulation data------
load('VADBCtTiConvTandM.mat');% load the data

% this data set contains flow variables along the wake centreline and 
% along lateral direction at some downstream locations.

% The investigated flow conditions are: 
% blockage ratio: B = 1%, 5%, 10% and 20%,
% turbine thrust coefficient: Ct = 0.36, 0.6259, 0.75, 0.8889, 
% inflow turbulence intensity: Ti = 1%, 5%, 10%, 20%.


% Each array contains 7 variables, and each variable consists of 1001
% sampling points. From the first column to the seventh column, the
% variables are in the order of 
% U:streamwise component of velocity
% rss: divergence of the Reynolds shear stresses
% epsilon: dissipation
% dp: pressure gradient along the streamwise direction dp/dx
% k: turbulent kinetic energy
% vt: eddy viscosity
% x: streamwise coordinates for centreline data./y: lateral coordinates for spanwise data.
% An actuator disc sits at (0,0,0).

% The arrays are named in this manner.
% centrelinexxx: the data is extracted along the wake centreline, from
% inlet to outlet of the computational domain.
% x200xxx: the data is extratced along y axis at x=200, since turbine
% diamater is 40, x=5D.
% x80xxx: the data is extracted at x=80 or 2D.
% xnwxxx: the data is extracted at the start of the far wake calculated by
% the proposed model.

% The flow condition is recorded in 'xxx' at the end of each array name.
% For example centrelineB0d1Ct6259Ti10 means this is the data along the
% wake centreline, the flow condition is B=0.1%, Ct=0.6259, Ti=10%. This is
% also the baseline flow condition, all other cases are created by
% modifying one flow condition. Thus, centrelineCt36's complete flow
% conditions are B=0.1%, Ct=0.36, Ti=10%.



% -------------turbine parameter and flow conditions
% the simulations were not non-dimensionlized, so we need the corresponding
% turbine parameter for the dimensionless model.The turbine parameter and
% the flow conditions are defined as follows.

D = 40;% turbine diameter
Uinf = 10; % Freestream velocity, U_{\infty}
L = 10; % mixing length in the incoming flow


% For different blockage ratios, we adjust the cross-sectional domain
% sizes. Different domain sizes are defined by its half lengths along y and
% z directions, ly and lz. The numbers at the end implies the corresponding
% blockage ratio.

ly20 = 40;% half width in y direction for B=20%
lz20 = 40;% half width in z direction for B=20%

ly10 = 55;% half width in y direction for B=10%
lz10 = 55;% half width in z direction for B=10%

ly5 = 80;% half width in y direction for B=5%
lz5 = 80;% half width in z direction for B=5%

ly1 = 175;% half width in y direction for B=1%
lz1 = 175;% half width in z direction for B=1%

ly0d1 = 550;% half width in y direction for B=0.1%
lz0d1 = 550;% half width in z direction for B=0.1%

% -------flow conditions parameters

% blockage ratios

B0d1 = 0.001;
B1 = 0.01;
B5 = 0.05;
B10 = 0.1;
B20 = 0.2;

% Thrust coefficients

Ct36 = 0.36;
Ct6259 = 0.6259;
Ct75 = 0.75;
Ct84 = 0.84;
Ct8889 = 0.8889;

% turbulent kinetic energy for different turbulence intensity

tke1 = 0.015; % Ti=1%
tke5 = 0.375; % Ti=5%
tke10 = 1.5; % Ti=10%
tke20 = 6; % Ti=20%


%% 

%--2. this section examines the validity of self-similar Gaussian profile------------

% this section
% * creates the data for an ideal Gaussian profile,
% * extracts simulation data,
% * calculates the velocity deficits dU,
% * finds the wake centreline velocity deficits C,
% * finds the half wake width y_{1/2}, 
% * plots simulation data against ideal Gaussian profile.

% create the data for ideal Gaussian profile
sigmaG = sqrt(-1/(2*log(0.5))); % half wake with of Gaussian profile
XG = [-20:0.1:20]; % define positions for ideal Gaussian profile
UdG = exp(-(XG).^2./(2.*sigmaG^2)); % calculate the ideal Gaussian profile

% extract simulation data (y/D,U/Uinf) for each flow condition
XCt36 = x80Ct36(:,7)/D;% y/D
UyCt36 = x80Ct36(:,1)/Uinf;% U/Uinf

XCt6259 = x80B0d1Ct6259Ti10(:,7)/D;
UyCt6259 = x80B0d1Ct6259Ti10(:,1)/Uinf;

XCt75 = x80Ct75(:,7)/D;
UyCt75 = x80Ct75(:,1)/Uinf;

XCt8889 = x80Ct8889(:,7)/D;
UyCt8889 = x80Ct8889(:,1)/Uinf;

XB1 = x80B1(:,7)/D;
UyB1 = x80B1(:,1)/Uinf;

XB5 = x80B5(:,7)/D;
UyB5 = x80B5(:,1)/Uinf;

XB10 = x80B10(:,7)/D;
UyB10 = x80B10(:,1)/Uinf;

XB20 = x80B20(:,7)/D;
UyB20 = x80B20(:,1)/Uinf;

XTi1 = x120Ti1(:,7)/D;
UyTi1 = x120Ti1(:,1)/Uinf;

XTi5 = x80Ti5(:,7)/D;
UyTi5 = x80Ti5(:,1)/Uinf;

XTi10 = x80B0d1Ct6259Ti10(:,7)/D;
UyTi10 = x80B0d1Ct6259Ti10(:,1)/Uinf;

XTi20 = x80Ti20(:,7)/D;
UyTi20 = x80Ti20(:,1)/Uinf;



% convert velocity to velocity deficit for each flow condition
UdCt36 = UyCt36(1)-UyCt36;
UdCt6259 = UyCt6259(1)-UyCt6259;
UdCt75 = UyCt75(1)-UyCt75;
UdCt8889 = UyCt8889(1)-UyCt8889;

UdB1 = UyB1(1)-UyB1;
UdB5 = UyB5(1)-UyB5;
UdB10 = UyB10(1)-UyB10;
UdB20 = UyB20(1)-UyB20;

UdTi1 = UyTi1(1)-UyTi1;
UdTi5 = UyTi5(1)-UyTi5;
UdTi10 = UyTi10(1)-UyTi10;
UdTi20 = UyTi20(1)-UyTi20;

% find the wake centreline/maximum velocity deficit C

nmid = (length(XCt36)+1)/2;% find the position at wake centreline, y=0

CCt36 = UyCt36(1)-UyCt36(nmid);
CCt6259 = UyCt6259(1)-UyCt6259(nmid);
CCt75 = UyCt75(1)-UyCt75(nmid);
CCt8889 = UyCt8889(1)-UyCt8889(nmid);

CB1 = UyB1(1)-UyB1(nmid);
CB5 = UyB5(1)-UyB5(nmid);
CB10 = UyB10(1)-UyB10(nmid);
CB20 = UyB20(1)-UyB20(nmid);

CTi1 = UyTi1(1)-UyTi1(nmid);
CTi5 = UyTi5(1)-UyTi5(nmid);
CTi10 = UyTi10(1)-UyTi10(nmid);
CTi20 = UyTi20(1)-UyTi20(nmid);

% find the position y of the half wake width in the array

gCt36 = abs(UdCt36-0.5*CCt36);
gCt6259 = abs(UdCt6259-0.5*CCt6259);
gCt75 = abs(UdCt75-0.5*CCt75);
gCt8889 = abs(UdCt8889-0.5*CCt8889);

gB1 = abs(UdB1-0.5*CB1);
gB5 = abs(UdB5-0.5*CB5);
gB10 = abs(UdB10-0.5*CB10);
gB20 = abs(UdB20-0.5*CB20);

gTi1 = abs(UdTi1-0.5*CTi1);
gTi5 = abs(UdTi5-0.5*CTi5);
gTi10 = abs(UdTi10-0.5*CTi10);
gTi20 = abs(UdTi20-0.5*CTi20);

nCt36 = find(gCt36 == min(gCt36));
nCt6259 = find(gCt6259 == min(gCt6259));
nCt75 = find(gCt75 == min(gCt75));
nCt8889 = find(gCt8889 == min(gCt8889));

nB1 = find(gB1 == min(gB1));
nB5 = find(gB5 == min(gB5));
nB10 = find(gB10 == min(gB10));
nB20 = find(gB20 == min(gB20));

nTi1 = find(gTi1 == min(gTi1));
nTi5 = find(gTi5 == min(gTi5));
nTi10 = find(gTi10 == min(gTi10));
nTi20 = find(gTi20 == min(gTi20));

% find the length of the half wake width
lCt36 = XCt36(nmid)-XCt36(nCt36(1));
lCt6259 = XCt6259(nmid)-XCt6259(nCt6259(1));
lCt75 = XCt75(nmid)-XCt75(nCt75(1));
lCt8889 = XCt8889(nmid)-XCt8889(nCt8889(1));

lB1 = XB1(nmid)-XB1(nB1(1));
lB5 = XB5(nmid)-XB5(nB5(1));
lB10 = XB10(nmid)-XB10(nB10(1));
lB20 = XB20(nmid)-XB20(nB20(1));

lTi1 = XTi1(nmid)-XTi1(nTi1(1));
lTi5 = XTi5(nmid)-XTi5(nTi5(1));
lTi10 = XTi10(nmid)-XTi10(nTi10(1));
lTi20 = XTi20(nmid)-XTi20(nTi20(1));

% variables to change the plot color
cd = 1.15;% parameter to change the plot color
cl = 0.8;% parameter to change the plot color

% plot simulation dU/C vs y/y_{1/2} against ideal Gaussian profile

figure('Name',"spanwise u");
plot(XG,UdG,'color',[0,0,0],'LineWidth',2.0,'LineStyle','-');
hold;
plot(XCt36/lCt36,UdCt36/CCt36,'color',[0.0,0.541*cd,0.847*cd],'LineWidth',2.0,'LineStyle','-.');
plot(XCt6259/lCt6259,UdCt6259/CCt6259,'color',[0.0,0.753*cd,0.639*cd],'LineWidth',2.0,'LineStyle','-.');
plot(XCt75/lCt75,UdCt75/CCt75,'color',[1,0.777*cd,0.0],'LineWidth',2.0,'LineStyle','-.');
plot(XCt8889/lCt8889,UdCt8889/CCt8889,'color',[0.949,0.675*cd,0.726*cd],'LineWidth',2.0,'LineStyle','-.');

plot(XB1/lB1,UdB1/CB1,'color',[0.0,0.541,0.847],'LineWidth',2.0,'LineStyle','--');
plot(XB5/lB5,UdB5/CB5,'color',[0.0,0.753,0.639],'LineWidth',2.0,'LineStyle','--');
plot(XB10/lB10,UdB10/CB10,'color',[1,0.777,0.0],'LineWidth',2.0,'LineStyle','--');
plot(XB20/lB20,UdB20/CB20,'color',[0.949,0.675,0.726],'LineWidth',2.0,'LineStyle','--');

plot(XTi1/lTi1,UdTi1/CTi1,'color',[0.0,0.541*cl,0.847*cl],'LineWidth',2.0,'LineStyle',':');
plot(XTi5/lTi5,UdTi5/CTi5,'color',[0.0,0.753*cl,0.639*cl],'LineWidth',2.0,'LineStyle',':');
plot(XTi10/lTi10,UdTi10/CTi10,'color',[1*cl,0.777*cl,0.0],'LineWidth',2.0,'LineStyle',':');
plot(XTi20/lTi20,UdTi20/CTi20,'color',[0.949*cl,0.675*cl,0.726*cl],'LineWidth',2.0,'LineStyle',':');
xlim([-4,4]);
ylim([-0.2,1.1]);

xlabel('$\hat{y}/y_{1/2}$','fontsize',18,'interpreter','latex');
ylabel('$\Delta \hat{U}/C$','fontsize',18,'interpreter','latex');
legend('Gaussian','$C_{t}=0.36$','$C_{t}=0.6259$','$C_{t}=0.75$','$C_{t}=0.8889$','$B=1\%$','$B=5\%$','$B=10\%$','$B=20\%$','$Ti=1\%$','$Ti=5\%$','$Ti=10\%$','$Ti=20\%$','Fontsize',16,'interpreter','latex');
set(gca,'Fontsize',18);
   x0 = 10;
   y0 = 10;
   width = 800;
   height = 600;
   set(gcf,'position',[x0,y0,width,height]);




   %--------3. extracts simulation data to examine the near wake model

   % extracting divergence of the Reynolds shear stresses
   rssCt36 = centrelineCt36(:,2);
   rssCt6259 = centrelineB0d1Ct6259Ti10(:,2);
   rssCt75 = centrelineCt75(:,2);
   rssCt8889 = centrelineCt8889(:,2);

   rssB1 = centrelineB1(:,2);
   rssB5 = centrelineB5(:,2);
   rssB10 = centrelineB10(:,2);
   rssB20 = centrelineB20(:,2);

   rssTi1 = centrelineTi1(:,2);
   rssTi5 = centrelineTi5(:,2);
   rssTi10 = centrelineB0d1Ct6259Ti10(:,2);
   rssTi20 = centrelineTi20(:,2);

   % extracting the streamwise pressure gradient dp/dx
   dpCt36 = centrelineCt36(:,4);
   dpCt6259 = centrelineB0d1Ct6259Ti10(:,4);
   dpCt75 = centrelineCt75(:,4);
   dpCt8889 = centrelineCt8889(:,4);

   dpB1 = centrelineB1(:,4);
   dpB5 = centrelineB5(:,4);
   dpB10 = centrelineB10(:,4);
   dpB20 = centrelineB20(:,4);

   dpTi1 = centrelineTi1(:,4);
   dpTi5 = centrelineTi5(:,4);
   dpTi10 = centrelineB0d1Ct6259Ti10(:,4);
   dpTi20 = centrelineTi20(:,4);

% calculates the streamwise interation of the divergence of the Reynolds
% shear stresses 'ssxxx' and the corresponding theoretical curve 'Sxxx' that predicts
% the intersection point between rss and ss.

% ssxxx is \int_{x_{inlet}}^{x} rss dx
% Sxx is the analytical curve ss=Ct(1-B)/2*exp(-x/D)

% note the last entry of the function near_wake_variables is set to be one
% for ss=rss.

X = centrelineB0d1Ct6259Ti10(:,7);% x axis coordinates, which is the same for all data sets

   [ssCt36,SCt36] = near_wake_variables(rssCt36,X,D,Ct36,Uinf,B0d1,1);
   [ssCt6259,SCt6259] = near_wake_variables(rssCt6259,X,D,Ct6259,Uinf,B0d1,1);
   [ssCt75,SCt75] = near_wake_variables(rssCt75,X,D,Ct75,Uinf,B0d1,1);
   [ssCt8889,SCt8889] = near_wake_variables(rssCt8889,X,D,Ct8889,Uinf,B0d1,1);

   [ssB1,SB1] = near_wake_variables(rssB1,X,D,Ct6259,Uinf,B1,1);
   [ssB5,SB5] = near_wake_variables(rssB5,X,D,Ct6259,Uinf,B5,1);
   [ssB10,SB10] = near_wake_variables(rssB10,X,D,Ct6259,Uinf,B10,1);
   [ssB20,SB20] = near_wake_variables(rssB20,X,D,Ct6259,Uinf,B20,1);


   [ssTi1,STi1] = near_wake_variables(rssTi1,X,D,Ct6259,Uinf,B0d1,1);
   [ssTi5,STi5] = near_wake_variables(rssTi5,X,D,Ct6259,Uinf,B0d1,1);
   [ssTi10,STi10] = near_wake_variables(rssTi10,X,D,Ct6259,Uinf,B0d1,1);
   [ssTi20,STi20] = near_wake_variables(rssTi20,X,D,Ct6259,Uinf,B0d1,1);
   




%% 

% plot of the divergence of the Reynolds shear stresses and its streamwise integration with the
% analytical curve that predicts their intersection point

% plot for varying blockage ratios
figure('Name',"analytcial solution vs ss and rss B");
plot(X/D,rssB1*D/Uinf^2,'color',[0.0,0.5412,0.8471],'LineWidth',2.0,'LineStyle','-');
hold on
plot(X/D,ssB1,'color',[1,0.6,0.0745],'LineWidth',2.0,'LineStyle','-');
plot(X/D,SB1,'color',[0.0,0.6039,0.0902],'LineWidth',2.0,'LineStyle','-');

plot(X/D,rssB5*D/Uinf^2,'color',[0.0,0.5412,0.8471],'LineWidth',2.0,'LineStyle','--');
plot(X/D,ssB5,'color',[1,0.6,0.0745],'LineWidth',2.0,'LineStyle','--');
plot(X/D,SB5,'color',[0.0,0.6039,0.0902],'LineWidth',2.0,'LineStyle','--');

plot(X/D,rssB10*D/Uinf^2,'color',[0.0,0.5412,0.8471],'LineWidth',2.0,'LineStyle','-.');
plot(X/D,ssB10,'color',[1,0.6,0.0745],'LineWidth',2.0,'LineStyle','-.');
plot(X/D,SB10,'color',[0.0,0.6039,0.0902],'LineWidth',2.0,'LineStyle','-.');

plot(X/D,rssB20*D/Uinf^2,'color',[0.0,0.5412,0.8471],'LineWidth',2.0,'LineStyle',':');
plot(X/D,ssB20,'color',[1,0.6,0.0745],'LineWidth',2.0,'LineStyle',':');
plot(X/D,SB20,'color',[0.0,0.6039,0.0902],'LineWidth',2.0,'LineStyle',':');

plot(-1,0,'color',[0,0,0],'LineWidth',2.0,'LineStyle','-');
plot(-1,0,'color',[0,0,0],'LineWidth',2.0,'LineStyle','--');
plot(-1,0,'color',[0,0,0],'LineWidth',2.0,'LineStyle','-.');
plot(-1,0,'color',[0,0,0],'LineWidth',2.0,'LineStyle',':');

plot(-1,0,'s','MarkerFaceColor',[0.0,0.5412,0.8471],'MarkerEdgeColor','none', 'MarkerSize', 12);
plot(-1,0,'s','MarkerFaceColor',[1,0.6,0.0745],'MarkerEdgeColor','none', 'MarkerSize', 12);
plot(-1,0,'s','MarkerFaceColor',[0.0,0.6039,0.0902],'MarkerEdgeColor','none', 'MarkerSize', 12);

ylim([-0.01,0.15]);
xlim([-0.3,7]);
xlabel('$\hat{x}$','fontsize',18,'interpreter','latex');
legend('','','','','','','','','','','','','$B=1\%$','$B=5\%$','$B=10\%$','$B=20\%$','$\mathcal{R}$','$\int^{\hat{x}}_{-\infty}\mathcal{R}d\xi$','Analytical solution','Fontsize',16,'interpreter','latex');
set(gca,'Fontsize',18);
%% 

% plot for varying thrust coefficients
figure('Name',"analytcial solution vs ss and rss Ct");
plot(X/D,rssCt36*D/Uinf^2,'color',[0.0,0.5412,0.8471],'LineWidth',2.0,'LineStyle','-');
hold on
plot(X/D,ssCt36,'color',[1,0.6,0.0745],'LineWidth',2.0,'LineStyle','-');
plot(X/D,SCt36,'color',[0.0,0.6039,0.0902],'LineWidth',2.0,'LineStyle','-');

plot(X/D,rssCt6259*D/Uinf^2,'color',[0.0,0.5412,0.8471],'LineWidth',2.0,'LineStyle','--');
plot(X/D,ssCt6259,'color',[1,0.6,0.0745],'LineWidth',2.0,'LineStyle','--');
plot(X/D,SCt6259,'color',[0.0,0.6039,0.0902],'LineWidth',2.0,'LineStyle','--');

plot(X/D,rssCt75*D/Uinf^2,'color',[0.0,0.5412,0.8471],'LineWidth',2.0,'LineStyle','-.');
plot(X/D,ssCt75,'color',[1,0.6,0.0745],'LineWidth',2.0,'LineStyle','-.');
plot(X/D,SCt75,'color',[0.0,0.6039,0.0902],'LineWidth',2.0,'LineStyle','-.');

plot(X/D,rssCt8889*D/Uinf^2,'color',[0.0,0.5412,0.8471],'LineWidth',2.0,'LineStyle',':');
plot(X/D,ssCt8889,'color',[1,0.6,0.0745],'LineWidth',2.0,'LineStyle',':');
plot(X/D,SCt8889,'color',[0.0,0.6039,0.0902],'LineWidth',2.0,'LineStyle',':');


plot(-1,0,'color',[0,0,0],'LineWidth',2.0,'LineStyle','-');
plot(-1,0,'color',[0,0,0],'LineWidth',2.0,'LineStyle','--');
plot(-1,0,'color',[0,0,0],'LineWidth',2.0,'LineStyle','-.');
plot(-1,0,'color',[0,0,0],'LineWidth',2.0,'LineStyle',':');

plot(-1,0,'s','MarkerFaceColor',[0.0,0.5412,0.8471],'MarkerEdgeColor','none', 'MarkerSize', 12);
plot(-1,0,'s','MarkerFaceColor',[1,0.6,0.0745],'MarkerEdgeColor','none', 'MarkerSize', 12);
plot(-1,0,'s','MarkerFaceColor',[0.0,0.6039,0.0902],'MarkerEdgeColor','none', 'MarkerSize', 12);

plot(X(373)/D,ssCt36(373),'o','MarkerFaceColor',[1.0,0.1,0.0902],'MarkerEdgeColor','none', 'MarkerSize', 6);
plot(X(369)/D,ssCt6259(369),'o','MarkerFaceColor',[1.0,0.1,0.0902],'MarkerEdgeColor','none', 'MarkerSize', 6);
plot(X(367)/D,ssCt75(367),'o','MarkerFaceColor',[1.0,0.1,0.0902],'MarkerEdgeColor','none', 'MarkerSize', 6);
plot(X(365)/D,ssCt8889(365)-0.002,'o','MarkerFaceColor',[1.0,0.1,0.0902],'MarkerEdgeColor','none', 'MarkerSize', 6);

ylim([-0.01,0.15]);
xlim([-0.3,7]);
xlabel('$\hat{x}$','fontsize',18,'interpreter','latex');
legend('','','','','','','','','','','','','$C_{t}=0.36$','$C_{t}=0.6259$','$C_{t}=0.75$','$C_{t}=0.8889$','$\mathcal{R}$','$\int^{\hat{x}}_{-\infty}\mathcal{R}d\xi$','Analytical solution','Fontsize',16,'interpreter','latex');
set(gca,'Fontsize',18);
%% 

% plot for varying inflow turbulence intensities
figure('Name',"analytcial solution vs ss and rss Ti");
plot(X/D,rssTi1*D/Uinf^2,'color',[0.0,0.5412,0.8471],'LineWidth',2.0,'LineStyle','-');
hold on
plot(X/D,ssTi1,'color',[1,0.6,0.0745],'LineWidth',2.0,'LineStyle','-');
plot(X/D,STi1,'color',[0.0,0.6039,0.0902],'LineWidth',2.0,'LineStyle','-');

plot(X/D,rssTi5*D/Uinf^2,'color',[0.0,0.5412,0.8471],'LineWidth',2.0,'LineStyle','--');
plot(X/D,ssTi5,'color',[1,0.6,0.0745],'LineWidth',2.0,'LineStyle','--');
plot(X/D,STi5,'color',[0.0,0.6039,0.0902],'LineWidth',2.0,'LineStyle','--');

plot(X/D,rssTi10*D/Uinf^2,'color',[0.0,0.5412,0.8471],'LineWidth',2.0,'LineStyle','-.');
plot(X/D,ssTi10,'color',[1,0.6,0.0745],'LineWidth',2.0,'LineStyle','-.');
plot(X/D,STi10,'color',[0.0,0.6039,0.0902],'LineWidth',2.0,'LineStyle','-.');

plot(X/D,rssTi20*D/Uinf^2,'color',[0.0,0.5412,0.8471],'LineWidth',2.0,'LineStyle',':');
plot(X/D,ssTi20,'color',[1,0.6,0.0745],'LineWidth',2.0,'LineStyle',':');
plot(X/D,STi20,'color',[0.0,0.6039,0.0902],'LineWidth',2.0,'LineStyle',':');

plot(-1,-1,'color',[0,0,0],'LineWidth',2.0,'LineStyle','-');
plot(-1,-1,'color',[0,0,0],'LineWidth',2.0,'LineStyle','--');
plot(-1,-1,'color',[0,0,0],'LineWidth',2.0,'LineStyle','-.');
plot(-1,-1,'color',[0,0,0],'LineWidth',2.0,'LineStyle',':');

plot(-1,-1,'s','MarkerFaceColor',[0.0,0.5412,0.8471],'MarkerEdgeColor','none', 'MarkerSize', 12);
plot(-1,-1,'s','MarkerFaceColor',[1,0.6,0.0745],'MarkerEdgeColor','none', 'MarkerSize', 12);
plot(-1,-1,'s','MarkerFaceColor',[0.0,0.6039,0.0902],'MarkerEdgeColor','none', 'MarkerSize', 12);
legend('','','','','','','','','','','','','$Ti=1\%$','$Ti=5\%$','$Ti=10\%$','$Ti=20\%$','$\mathcal{R}$','$\int^{\hat{x}}_{-\infty}\mathcal{R}d\xi$','Analytical solution','Fontsize',16,'interpreter','latex');
ylim([-0.01,0.15]);
xlim([-0.3,7]);
xlabel('$\hat{x}$','fontsize',18,'interpreter','latex');
set(gca,'Fontsize',18);


%% for results section
% -------------------4. Verification of the proposed model by simulation wake centreline veloicty and comparison with other wake models

% extracting simulation velocity and eddy viscosity along wake centreline
% for verfication

VTCt36 = centrelineCt36(:,6);
UCt36 = centrelineCt36(:,1);

VTCt6259 = centrelineB0d1Ct6259Ti10(:,6);
UCt6259 = centrelineB0d1Ct6259Ti10(:,1);

VTCt75 = centrelineCt75(:,6);
UCt75 = centrelineCt75(:,1);

VTCt8889 = centrelineCt8889(:,6);
UCt8889 = centrelineCt8889(:,1);

VTB1 = centrelineB1(:,6);
UB1 = centrelineB1(:,1);

VTB5 = centrelineB5(:,6);
UB5 = centrelineB5(:,1);

VTB10 = centrelineB10(:,6);
UB10 = centrelineB10(:,1);

VTB20 = centrelineB20(:,6);
UB20 = centrelineB20(:,1);

VTTi1 = centrelineTi1(:,6);
UTi1 = centrelineTi1(:,1);

VTTi5 = centrelineTi5(:,6);
UTi5 = centrelineTi5(:,1);

VTTi10 = centrelineB0d1Ct6259Ti10(:,6);
UTi10 = centrelineB0d1Ct6259Ti10(:,1);

VTTi20 = centrelineTi20(:,6);
UTi20 = centrelineTi20(:,1);
%% 

% function that calculates the results of the proposed model with different
% eddy viscosity inputs and the BP model. The function outputs are
% b4i1Gxxx: bypass velocity predicted by the proposed new model with eddy
% viscosity model suggested by Gunn
% sigma4iGxxx: wake characteristic width/standard deviation of the Gaussian
% profile predicted by the proposed new model with eddy viscosity model suggested by Gunn
% b4i1xxx: bypass velocity predicted by the proposed new model with eddy
% viscosity extracted from the simulations
% sigma4ixxx: wake characteristic width/standard deviation of the Gaussian
% profile predicted by the proposed new model with eddy viscosity extracted from the simulations
% Copxxx: wake centreline velocity deficit extratced from the simulations
% Cmxxx: wake centreline velocity deficit predicted by the proposed new model with eddy viscosity extracted from the simulations
% Ccpxxx: wake centreline velocity deficit predicted by the BP model
% CmGxxx: wake centreline velocity deficit predicted by the proposed new model with eddy viscosity model suggested by Gunn
% nsxxx: position of starting point of the proposed new wake model with
% vt_{sim} in the array X
% nspsxxx: position of starting point of the BP model in the array X
% nsGxxx: position of starting point of the proposed new wake model with
% vt_{model} in the array X
% dpdxxxx: analytical pressure gradient along streamwise direction
% calculated by the vortex sheet theory
% Ct_effxxx: Ct-\delta p A_{c}/(0.5 \rho Uinf^2 Ad)
% sigmaRANSxxx: wake characteristic width/standard deviation of the Gaussian
% profile calculated using the momentum conservation and the wake
% centreline velocity deficit extracted from the simulations

[b4i1GCt36,sigma4iGCt36,b4i1Ct36,sigma4iCt36,CopCt36,CmCt36,CcpCt36,CmGCt36,nsCt36,nspaCt36,nsGCt36,xnwmCt36,dpdxCt36,Ct_effCt36,sigmaRANSCt36]=complete_wake_model_with_mixing2(X,VTCt36,UCt36,ly0d1,lz0d1,D,Ct36,Uinf,tke10,L);
[b4i1GCt6259,sigma4iGCt6259,b4i1Ct6259,sigma4iCt6259,CopCt6259,CmCt6259,CcpCt6259,CmGCt6259,nsCt6259,nspaCt6259,nsGCt6259,xnwmCt6259,dpdxCt6259,Ct_effCt6259,sigmaRANSCt6259]=complete_wake_model_with_mixing2(X,VTCt6259,UCt6259,ly0d1,lz0d1,D,Ct6259,Uinf,tke10,L);
[b4i1GCt75,sigma4iGCt75,b4i1Ct75,sigma4iCt75,CopCt75,CmCt75,CcpCt75,CmGCt75,nsCt75,nspaCt75,nsGCt75,xnwmCt75,dpdxCt75,Ct_effCt75,sigmaRANSCt75]=complete_wake_model_with_mixing2(X,VTCt75,UCt75,ly0d1,lz0d1,D,Ct75,Uinf,tke10,L);
[b4i1GCt8889,sigma4iGCt8889,b4i1Ct8889,sigma4iCt8889,CopCt8889,CmCt8889,CcpCt8889,CmGCt8889,nsCt8889,nspaCt8889,nsGCt8889,xnwmCt8889,dpdxCt8889,Ct_effCt8889,sigmaRANSCt8889]=complete_wake_model_with_mixing2(X,VTCt8889,UCt8889,ly0d1,lz0d1,D,Ct8889,Uinf,tke10,L);


[b4i1GB1,sigma4iGB1,b4i1B1,sigma4iB1,CopB1,CmB1,CcpB1,CmGB1,nsB1,nspaB1,nsGB1,xnwmB1,dpdxB1,Ct_effB1,sigmaRANSB1]=complete_wake_model_with_mixing2(X,VTB1,UB1,ly1,lz1,D,Ct6259,Uinf,tke10,L);
[b4i1GB5,sigma4iGB5,b4i1B5,sigma4iB5,CopB5,CmB5,CcpB5,CmGB5,nsB5,nspaB5,nsGB5,xnwmB5,dpdxB5,Ct_effB5,sigmaRANSB5]=complete_wake_model_with_mixing2(X,VTB5,UB5,ly5,lz5,D,Ct6259,Uinf,tke10,L);
[b4i1GB10,sigma4iGB10,b4i1B10,sigma4iB10,CopB10,CmB10,CcpB10,CmGB10,nsB10,nspaB10,nsGB10,xnwmB10,dpdxB10,Ct_effB10,sigmaRANSB10]=complete_wake_model_with_mixing2(X,VTB10,UB10,ly10,lz10,D,Ct6259,Uinf,tke10,L);
[b4i1GB20,sigma4iGB20,b4i1B20,sigma4iB20,CopB20,CmB20,CcpB20,CmGB20,nsB20,nspaB20,nsGB20,xnwmB20,dpdxB20,Ct_effB20,sigmaRANSB20]=complete_wake_model_with_mixing2(X,VTB20,UB20,ly20,lz20,D,Ct6259,Uinf,tke10,L);

[b4i1GTi1,sigma4iGTi1,b4i1Ti1,sigma4iTi1,CopTi1,CmTi1,CcpTi1,CmGTi1,nsTi1,nspaTi1,nsGTi1,xnwmTi1,dpdxTi1,Ct_effTi1,sigmaRANSTi1]=complete_wake_model_with_mixing2(X,VTTi1,UTi1,ly0d1,lz0d1,D,Ct6259,Uinf,tke1,L);
[b4i1GTi5,sigma4iGTi5,b4i1Ti5,sigma4iTi5,CopTi5,CmTi5,CcpTi5,CmGTi5,nsTi5,nspaTi5,nsGTi5,xnwmTi5,dpdxTi5,Ct_effTi5,sigmaRANSTi5]=complete_wake_model_with_mixing2(X,VTTi5,UTi5,ly0d1,lz0d1,D,Ct6259,Uinf,tke5,L);
[b4i1GTi10,sigma4iGTi10,b4i1Ti10,sigma4iTi10,CopTi10,CmTi10,CcpTi10,CmGTi10,nsTi10,nspaTi10,nsGTi10,xnwmTi10,dpdxTi10,Ct_effTi10,sigmaRANSTi10]=complete_wake_model_with_mixing2(X,VTTi10,UTi10,ly0d1,lz0d1,D,Ct6259,Uinf,tke10,L);
[b4i1GTi20,sigma4iGTi20,b4i1Ti20,sigma4iTi20,CopTi20,CmTi20,CcpTi20,CmGTi20,nsTi20,nspaTi20,nsGTi20,xnwmTi20,dpdxTi20,Ct_effTi20,sigmaRANSTi20]=complete_wake_model_with_mixing2(X,VTTi20,UTi20,ly0d1,lz0d1,D,Ct6259,Uinf,tke20,L);




%% 

% plot of wake centreline velocity predicted by different analytical wake models and the
% simulations for different thrust coefficients
t = tiledlayout(2,2,'TileSpacing','Compact');

nexttile
plot(X/D,1-CopCt36,'color',[0.0,0.5412,0.8471],'LineWidth',2.0,'LineStyle','-');
hold on
plot(X(nsCt36:end)/D,1-CmCt36(nsCt36:end),'color',[1,0.7,0.0745],'LineWidth',2.0,'LineStyle','-.');
plot(X(nsGCt36:end)/D,1-CmGCt36(nsGCt36:end),'color',[0.849,0.105,0.226],'LineWidth',2.0,'LineStyle','--');
plot(X(nspaCt36:end)/D,1-CcpCt36(nspaCt36:end),'color',[0.349,0.899,0.426],'LineWidth',2.0,'LineStyle','--');
legend('Simulation','Proposed model ($\nu_{t_{sim}}$)','Proposed model ($\nu_{t_{model}}$)','BP model','Fontsize',18,'box','off','interpreter','latex');
title(['$C_{t}$=0.36'],'fontsize',18,'interpreter','latex');
ylim([0.5,1]);
xlim([-2,15]);
ylabel('$\hat{U}$','fontsize',18,'interpreter','latex');
xlabel('$\hat{x}$','fontsize',18,'interpreter','latex');
set(gca,'Fontsize',16);

nexttile
plot(X/D,1-CopCt6259,'color',[0.0,0.5412,0.8471],'LineWidth',2.0,'LineStyle','-');
hold on
plot(X(nsCt6259:end)/D,1-CmCt6259(nsCt6259:end),'color',[1,0.7,0.0745],'LineWidth',2.0,'LineStyle','-.');
plot(X(nsGCt6259:end)/D,1-CmGCt6259(nsGCt6259:end),'color',[0.849,0.105,0.226],'LineWidth',2.0,'LineStyle','--');
plot(X(nspaCt6259:end)/D,1-CcpCt6259(nspaCt6259:end),'color',[0.349,0.899,0.426],'LineWidth',2.0,'LineStyle','--');
% legend('Simulation','Proposed model','BP model','Fontsize',18,'box','off','interpreter','latex');
title(['$C_{t}$=0.6259'],'fontsize',18,'interpreter','latex');
ylim([0.5,1]);
xlim([-2,15]);
ylabel('$\hat{U}$','fontsize',18,'interpreter','latex');
xlabel('$\hat{x}$','fontsize',18,'interpreter','latex');
set(gca,'Fontsize',16);

nexttile
plot(X/D,1-CopCt75,'color',[0.0,0.5412,0.8471],'LineWidth',2.0,'LineStyle','-');
hold on
plot(X(nsCt75:end)/D,1-CmCt75(nsCt75:end),'color',[1,0.7,0.0745],'LineWidth',2.0,'LineStyle','-.');
plot(X(nsGCt75:end)/D,1-CmGCt75(nsGCt75:end),'color',[0.849,0.105,0.226],'LineWidth',2.0,'LineStyle','--');
plot(X(nspaCt75:end)/D,1-CcpCt75(nspaCt75:end),'color',[0.349,0.899,0.426],'LineWidth',2.0,'LineStyle','--');
% legend('Simulation','Proposed model','BP model','Fontsize',18,'box','off','interpreter','latex');
title(['$C_{t}$=0.75'],'fontsize',18,'interpreter','latex');
ylim([0.5,1]);
xlim([-2,15]);
ylabel('$\hat{U}$','fontsize',18,'interpreter','latex');
xlabel('$\hat{x}$','fontsize',18,'interpreter','latex');
set(gca,'Fontsize',16);

nexttile
plot(X/D,1-CopCt8889,'color',[0.0,0.5412,0.8471],'LineWidth',2.0,'LineStyle','-');
hold on
plot(X(nsCt8889:end)/D,1-CmCt8889(nsCt8889:end),'color',[1,0.7,0.0745],'LineWidth',2.0,'LineStyle','-.');
plot(X(nsGCt8889:end)/D,1-CmGCt8889(nsGCt8889:end),'color',[0.849,0.105,0.226],'LineWidth',2.0,'LineStyle','--');
plot(X(nspaCt8889:end)/D,1-CcpCt8889(nspaCt8889:end),'color',[0.349,0.899,0.426],'LineWidth',2.0,'LineStyle','--');
% legend('Simulation','Proposed model','BP model','Fontsize',18,'box','off','interpreter','latex');
title(['$C_{t}$=0.8889'],'fontsize',18,'interpreter','latex');
ylim([0.5,1]);
xlim([-2,15]);
ylabel('$\hat{U}$','fontsize',18,'interpreter','latex');
xlabel('$\hat{x}$','fontsize',18,'interpreter','latex');
set(gca,'Fontsize',16);

aCt36 = (1-CmCt36(nsCt36:end))./(1-CopCt36(nsCt36:end));
aCt6259 = (1-CmCt6259(nsCt6259:end))./(1-CopCt6259(nsCt6259:end));
aCt75 = (1-CmCt75(nsCt75:end))./(1-CopCt75(nsCt75:end));
aCt8889 = (1-CmCt8889(nsCt8889:end))./(1-CopCt8889(nsCt8889:end));

aGCt36 = (1-CmGCt36(nsGCt36:end))./(1-CopCt36(nsGCt36:end));
aGCt6259 = (1-CmGCt6259(nsGCt6259:end))./(1-CopCt6259(nsGCt6259:end));
aGCt75 = (1-CmGCt75(nsGCt75:end))./(1-CopCt75(nsGCt75:end));
aGCt8889 = (1-CmGCt8889(nsGCt8889:end))./(1-CopCt8889(nsGCt8889:end));

apCt36 = (1-CcpCt36(nspaCt36:end))./(1-CopCt36(nspaCt36:end));
apCt6259 = (1-CcpCt6259(nspaCt6259:end))./(1-CopCt6259(nspaCt6259:end));
apCt75 = (1-CcpCt75(nspaCt75:end))./(1-CopCt75(nspaCt75:end));
apCt8889 = (1-CcpCt8889(nspaCt8889:end))./(1-CopCt8889(nspaCt8889:end));

% calculate the maximum error and the root mean square error of each model
% for different thrust coefficients

mseCt36 = mean((aCt36 - 1).^2);   % Mean Squared Error
maxeCt36 = max(abs((aCt36 - 1)));   % Maximum Error
rmseCt36 = sqrt(mseCt36);% root mean squre error

mseCt6259 = mean((aCt6259 - 1).^2);   % Mean Squared Error
maxeCt6259 = max(abs((aCt6259 - 1)));   % Maximum Error
rmseCt6259 = sqrt(mseCt6259);% root mean squre error

mseCt75 = mean((aCt75 - 1).^2);   % Mean Squared Error
maxeCt75 = max(abs((aCt75 - 1)));   % Maximum Error
rmseCt75 = sqrt(mseCt75);% root mean squre error

mseCt8889 = mean((aCt8889 - 1).^2);   % Mean Squared Error
maxeCt8889 = max(abs((aCt8889 - 1)));   % Maximum Error
rmseCt8889 = sqrt(mseCt8889);% root mean squre error


mseGCt36 = mean((aGCt36 - 1).^2);   % Mean Squared Error
maxeGCt36 = max(abs((aGCt36 - 1)));   % Maximum Error
rmseGCt36 = sqrt(mseGCt36);% root mean squre error

mseGCt6259 = mean((aGCt6259 - 1).^2);   % Mean Squared Error
maxeGCt6259 = max(abs((aGCt6259 - 1)));   % Maximum Error
rmseGCt6259 = sqrt(mseGCt6259);% root mean squre error

mseGCt75 = mean((aGCt75 - 1).^2);   % Mean Squared Error
maxeGCt75 = max(abs((aGCt75 - 1)));   % Maximum Error
rmseGCt75 = sqrt(mseGCt75);% root mean squre error

mseGCt8889 = mean((aGCt8889 - 1).^2);   % Mean Squared Error
maxeGCt8889 = max(abs((aGCt8889 - 1)));   % Maximum Error
rmseGCt8889 = sqrt(mseGCt8889);% root mean squre error


msepCt36 = mean((apCt36 - 1).^2);   % Mean Squared Error
maxepCt36 = max(abs((apCt36 - 1)));   % Maximum Error
rmsepCt36 = sqrt(msepCt36);% root mean squre error

msepCt6259 = mean((apCt6259 - 1).^2);   % Mean Squared Error
maxepCt6259 = max(abs((apCt6259 - 1)));   % Maximum Error
rmsepCt6259 = sqrt(msepCt6259);% root mean squre error

msepCt75 = mean((apCt75 - 1).^2);   % Mean Squared Error
maxepCt75 = max(abs((apCt75 - 1)));   % Maximum Error
rmsepCt75 = sqrt(msepCt75);% root mean squre error

msepCt8889 = mean((apCt8889 - 1).^2);   % Mean Squared Error
maxepCt8889 = max(abs((apCt8889 - 1)));   % Maximum Error
rmsepCt8889 = sqrt(msepCt8889);% root mean squre error
%% 

% plot of wake centreline velocity predicted by different analytical wake models and the
% simulations for different blockage ratios

t = tiledlayout(2,2,'TileSpacing','Compact');

nexttile
plot(X/D,1-CopB1,'color',[0.0,0.5412,0.8471],'LineWidth',2.0,'LineStyle','-');
hold on
plot(X(nsB1:end)/D,1-CmB1(nsB1:end),'color',[1,0.7,0.0745],'LineWidth',2.0,'LineStyle','-.');
plot(X(nsGB1:end)/D,1-CmGB1(nsGB1:end),'color',[0.849,0.105,0.226],'LineWidth',2.0,'LineStyle','--');
plot(X(nspaB1:end)/D,1-CcpB1(nspaB1:end),'color',[0.349,0.899,0.426],'LineWidth',2.0,'LineStyle','--');
legend('Simulation','Proposed model ($\nu_{t_{sim}}$)','Proposed model ($\nu_{t_{model}}$)','BP model','Fontsize',18,'box','off','interpreter','latex');
title(['$B=1\%$'],'fontsize',18,'interpreter','latex');
ylim([0.5,1]);
xlim([-2,15]);
ylabel('$\hat{U}$','fontsize',18,'interpreter','latex');
xlabel('$\hat{x}$','fontsize',18,'interpreter','latex');
set(gca,'Fontsize',16);

nexttile
plot(X/D,1-CopB5,'color',[0.0,0.5412,0.8471],'LineWidth',2.0,'LineStyle','-');
hold on
plot(X(nsB5:end)/D,1-CmB5(nsB5:end),'color',[1,0.7,0.0745],'LineWidth',2.0,'LineStyle','-.');
plot(X(nsGB5:end)/D,1-CmGB5(nsGB5:end),'color',[0.849,0.105,0.226],'LineWidth',2.0,'LineStyle','--');
plot(X(nspaB5:end)/D,1-CcpB5(nspaB5:end),'color',[0.349,0.899,0.426],'LineWidth',2.0,'LineStyle','--');
% legend('Simulation','Proposed model','BP model','Fontsize',18,'box','off','interpreter','latex');
title(['$B=5\%$'],'fontsize',18,'interpreter','latex');
ylim([0.5,1]);
xlim([-2,15]);
ylabel('$\hat{U}$','fontsize',18,'interpreter','latex');
xlabel('$\hat{x}$','fontsize',18,'interpreter','latex');
set(gca,'Fontsize',16);

nexttile
plot(X/D,1-CopB10,'color',[0.0,0.5412,0.8471],'LineWidth',2.0,'LineStyle','-');
hold on
plot(X(nsB10:end)/D,1-CmB10(nsB10:end),'color',[1,0.7,0.0745],'LineWidth',2.0,'LineStyle','-.');
plot(X(nsGB10:end)/D,1-CmGB10(nsGB10:end),'color',[0.849,0.105,0.226],'LineWidth',2.0,'LineStyle','--');
plot(X(nspaB10:end)/D,1-CcpB10(nspaB10:end),'color',[0.349,0.899,0.426],'LineWidth',2.0,'LineStyle','--');
% legend('Simulation','Proposed model','BP model','Fontsize',18,'box','off','interpreter','latex');
title(['$B=10\%$'],'fontsize',18,'interpreter','latex');
ylim([0.5,1]);
xlim([-2,15]);
ylabel('$\hat{U}$','fontsize',18,'interpreter','latex');
xlabel('$\hat{x}$','fontsize',18,'interpreter','latex');
set(gca,'Fontsize',16);

nexttile
plot(X/D,1-CopB20,'color',[0.0,0.5412,0.8471],'LineWidth',2.0,'LineStyle','-');
hold on
plot(X(nsB20:end)/D,1-CmB20(nsB20:end),'color',[1,0.7,0.0745],'LineWidth',2.0,'LineStyle','-.');
plot(X(nsGB20:end)/D,1-CmGB20(nsGB20:end),'color',[0.849,0.105,0.226],'LineWidth',2.0,'LineStyle','--');
plot(X(nspaB20:end)/D,1-CcpB20(nspaB20:end),'color',[0.349,0.899,0.426],'LineWidth',2.0,'LineStyle','--');
% legend('Simulation','Proposed model','BP model','Fontsize',18,'box','off','interpreter','latex');
title(['$B=20\%$'],'fontsize',18,'interpreter','latex');
ylim([0.5,1]);
xlim([-2,15]);
ylabel('$\hat{U}$','fontsize',18,'interpreter','latex');
xlabel('$\hat{x}$','fontsize',18,'interpreter','latex');
set(gca,'Fontsize',16);

% calculate the maximum error and the root mean square error of each model
% for different blockage ratios

aB1 = (1-CmB1(nsB1:end))./(1-CopB1(nsB1:end));
aB5 = (1-CmB5(nsB5:end))./(1-CopB5(nsB5:end));
aB10 = (1-CmB10(nsB10:end))./(1-CopB10(nsB10:end));
aB20 = (1-CmB20(nsB20:end))./(1-CopB20(nsB20:end));

aGB1 = (1-CmGB1(nsGB1:end))./(1-CopB1(nsGB1:end));
aGB5 = (1-CmGB5(nsGB5:end))./(1-CopB5(nsGB5:end));
aGB10 = (1-CmGB10(nsGB10:end))./(1-CopB10(nsGB10:end));
aGB20 = (1-CmGB20(nsGB20:end))./(1-CopB20(nsGB20:end));

apB1 = (1-CcpB1(nspaB1:end))./(1-CopB1(nspaB1:end));
apB5 = (1-CcpB5(nspaB5:end))./(1-CopB5(nspaB5:end));
apB10 = (1-CcpB10(nspaB10:end))./(1-CopB10(nspaB10:end));
apB20 = (1-CcpB20(nspaB20:end))./(1-CopB20(nspaB20:end));

mseB1 = mean((aB1 - 1).^2);   % Mean Squared Error
maxeB1 = max(abs((aB1 - 1)));   % Maximum Error
rmseB1 = sqrt(mseB1);% root mean squre error

mseB5 = mean((aB5 - 1).^2);   % Mean Squared Error
maxeB5 = max(abs((aB5 - 1)));   % Maximum Error
rmseB5 = sqrt(mseB5);% root mean squre error

mseB10 = mean((aB10 - 1).^2);   % Mean Squared Error
maxeB10 = max(abs((aB10 - 1)));   % Maximum Error
rmseB10 = sqrt(mseB10);% root mean squre error

mseB20 = mean((aB20 - 1).^2);   % Mean Squared Error
maxeB20 = max(abs((aB20 - 1)));   % Maximum Error
rmseB20 = sqrt(mseB20);% root mean squre error


mseGB1 = mean((aGB1 - 1).^2);   % Mean Squared Error
maxeGB1 = max(abs((aGB1 - 1)));   % Maximum Error
rmseGB1 = sqrt(mseGB1);% root mean squre error

mseGB5 = mean((aGB5 - 1).^2);   % Mean Squared Error
maxeGB5 = max(abs((aGB5 - 1)));   % Maximum Error
rmseGB5 = sqrt(mseGB5);% root mean squre error

mseGB10 = mean((aGB10 - 1).^2);   % Mean Squared Error
maxeGB10 = max(abs((aGB10 - 1)));   % Maximum Error
rmseGB10 = sqrt(mseGB10);% root mean squre error

mseGB20 = mean((aGB20 - 1).^2);   % Mean Squared Error
maxeGB20 = max(abs((aGB20 - 1)));   % Maximum Error
rmseGB20 = sqrt(mseGB20);% root mean squre error


msepB1 = mean((apB1 - 1).^2);   % Mean Squared Error
maxepB1 = max(abs((apB1 - 1)));   % Maximum Error
rmsepB1 = sqrt(msepB1);% root mean squre error

msepB5 = mean((apB5 - 1).^2);   % Mean Squared Error
maxepB5 = max(abs((apB5 - 1)));   % Maximum Error
rmsepB5 = sqrt(msepB5);% root mean squre error

msepB10 = mean((apB10 - 1).^2);   % Mean Squared Error
maxepB10 = max(abs((apB10 - 1)));   % Maximum Error
rmsepB10 = sqrt(msepB10);% root mean squre error

msepB20 = mean((apB20 - 1).^2);   % Mean Squared Error
maxepB20 = max(abs((apB20 - 1)));   % Maximum Error
rmsepB20 = sqrt(msepB20);% root mean squre error
%% 

% plot of wake centreline velocity predicted by different analytical wake models and the
% simulations for different inflow turbulence intensities
t = tiledlayout(2,2,'TileSpacing','Compact');

nexttile
plot(X/D,1-CopTi1,'color',[0.0,0.5412,0.8471],'LineWidth',2.0,'LineStyle','-');
hold on
plot(X(nsTi1:end)/D,1-CmTi1(nsTi1:end),'color',[1,0.7,0.0745],'LineWidth',2.0,'LineStyle','-.');
plot(X(nsGTi1:end)/D,1-CmGTi1(nsGTi1:end),'color',[0.849,0.105,0.226],'LineWidth',2.0,'LineStyle','--');
plot(X(nspaTi1:end)/D,1-CcpTi1(nspaTi1:end),'color',[0.349,0.899,0.426],'LineWidth',2.0,'LineStyle','--');
% legend('Simulation','Proposed model (sim $\nu_{t}$)','Proposed model (model $\nu_{t}$)','BP model','Fontsize',18,'box','off','interpreter','latex');
title(['$Ti=1\%$'],'fontsize',18,'interpreter','latex');
ylim([0.5,1]);
xlim([-2,15]);
ylabel('$\hat{U}$','fontsize',18,'interpreter','latex');
xlabel('$\hat{x}$','fontsize',18,'interpreter','latex');
set(gca,'Fontsize',16);

nexttile
plot(X/D,1-CopTi5,'color',[0.0,0.5412,0.8471],'LineWidth',2.0,'LineStyle','-');
hold on
plot(X(nsTi5:end)/D,1-CmTi5(nsTi5:end),'color',[1,0.7,0.0745],'LineWidth',2.0,'LineStyle','-.');
plot(X(nsGTi5:end)/D,1-CmGTi5(nsGTi5:end),'color',[0.849,0.105,0.226],'LineWidth',2.0,'LineStyle','--');
plot(X(nspaTi5:end)/D,1-CcpTi5(nspaTi5:end),'color',[0.349,0.899,0.426],'LineWidth',2.0,'LineStyle','--');
% legend('Simulation','Proposed model','BP model','Fontsize',18,'box','off','interpreter','latex');
title(['$Ti=5\%$'],'fontsize',18,'interpreter','latex');
ylim([0.5,1]);
xlim([-2,15]);
ylabel('$\hat{U}$','fontsize',18,'interpreter','latex');
xlabel('$\hat{x}$','fontsize',18,'interpreter','latex');
set(gca,'Fontsize',16);

nexttile
plot(X/D,1-CopTi10,'color',[0.0,0.5412,0.8471],'LineWidth',2.0,'LineStyle','-');
hold on
plot(X(nsTi10:end)/D,1-CmTi10(nsTi10:end),'color',[1,0.7,0.0745],'LineWidth',2.0,'LineStyle','-.');
plot(X(nsGTi10:end)/D,1-CmGTi10(nsGTi10:end),'color',[0.849,0.105,0.226],'LineWidth',2.0,'LineStyle','--');
plot(X(nspaTi10:end)/D,1-CcpTi10(nspaTi10:end),'color',[0.349,0.899,0.426],'LineWidth',2.0,'LineStyle','--');
% legend('Simulation','Proposed model','BP model','Fontsize',18,'box','off','interpreter','latex');
title(['$Ti=10\%$'],'fontsize',18,'interpreter','latex');
ylim([0.5,1]);
xlim([-2,15]);
ylabel('$\hat{U}$','fontsize',18,'interpreter','latex');
xlabel('$\hat{x}$','fontsize',18,'interpreter','latex');
set(gca,'Fontsize',16);

nexttile
plot(X/D,1-CopTi20,'color',[0.0,0.5412,0.8471],'LineWidth',2.0,'LineStyle','-');
hold on
plot(X(nsTi20:end)/D,1-CmTi20(nsTi20:end),'color',[1,0.7,0.0745],'LineWidth',2.0,'LineStyle','-.');
plot(X(nsGTi20:end)/D,1-CmGTi20(nsGTi20:end),'color',[0.849,0.105,0.226],'LineWidth',2.0,'LineStyle','--');
plot(X(nspaTi20:end)/D,1-CcpTi20(nspaTi20:end),'color',[0.349,0.899,0.426],'LineWidth',2.0,'LineStyle','--');
legend('Simulation','Proposed model ($\nu_{t_{sim}}$)','Proposed model ($\nu_{t_{model}}$)','BP model','Fontsize',18,'box','off','interpreter','latex');
title(['$Ti=20\%$'],'fontsize',18,'interpreter','latex');
ylim([0.5,1]);
xlim([-2,15]);
ylabel('$\hat{U}$','fontsize',18,'interpreter','latex');
xlabel('$\hat{x}$','fontsize',18,'interpreter','latex');
set(gca,'Fontsize',16);

aTi1 = (1-CmTi1(nsTi1:end))./(1-CopTi1(nsTi1:end));
aTi5 = (1-CmTi5(nsTi5:end))./(1-CopTi5(nsTi5:end));
aTi10 = (1-CmTi10(nsTi10:end))./(1-CopTi10(nsTi10:end));
aTi20 = (1-CmTi20(nsTi20:end))./(1-CopTi20(nsTi20:end));

aGTi1 = (1-CmGTi1(nsGTi1:end))./(1-CopTi1(nsGTi1:end));
aGTi5 = (1-CmGTi5(nsGTi5:end))./(1-CopTi5(nsGTi5:end));
aGTi10 = (1-CmGTi10(nsGTi10:end))./(1-CopTi10(nsGTi10:end));
aGTi20 = (1-CmGTi20(nsGTi20:end))./(1-CopTi20(nsGTi20:end));

apTi1 = (1-CcpTi1(nspaTi1:end))./(1-CopTi1(nspaTi1:end));
apTi5 = (1-CcpTi5(nspaTi5:end))./(1-CopTi5(nspaTi5:end));
apTi10 = (1-CcpTi10(nspaTi10:end))./(1-CopTi10(nspaTi10:end));
apTi20 = (1-CcpTi20(nspaTi20:end))./(1-CopTi20(nspaTi20:end));

% calculate the maximum error and the root mean square error of each model
% for different inflow turbulence intensities

mseTi1 = mean((aTi1 - 1).^2);   % Mean Squared Error
maxeTi1 = max(abs((aTi1 - 1)));   % Maximum Error
rmseTi1 = sqrt(mseTi1);% root mean squre error

mseTi5 = mean((aTi5 - 1).^2);   % Mean Squared Error
maxeTi5 = max(abs((aTi5 - 1)));   % Maximum Error
rmseTi5 = sqrt(mseTi5);% root mean squre error

mseTi10 = mean((aTi10 - 1).^2);   % Mean Squared Error
maxeTi10 = max(abs((aTi10 - 1)));   % Maximum Error
rmseTi10 = sqrt(mseTi10);% root mean squre error

mseTi20 = mean((aTi20 - 1).^2);   % Mean Squared Error
maxeTi20 = max(abs((aTi20 - 1)));   % Maximum Error
rmseTi20 = sqrt(mseTi20);% root mean squre error


mseGTi1 = mean((aGTi1 - 1).^2);   % Mean Squared Error
maxeGTi1 = max(abs((aGTi1 - 1)));   % Maximum Error
rmseGTi1 = sqrt(mseGTi1);% root mean squre error

mseGTi5 = mean((aGTi5 - 1).^2);   % Mean Squared Error
maxeGTi5 = max(abs((aGTi5 - 1)));   % Maximum Error
rmseGTi5 = sqrt(mseGTi5);% root mean squre error

mseGTi10 = mean((aGTi10 - 1).^2);   % Mean Squared Error
maxeGTi10 = max(abs((aGTi10 - 1)));   % Maximum Error
rmseGTi10 = sqrt(mseGTi10);% root mean squre error

mseGTi20 = mean((aGTi20 - 1).^2);   % Mean Squared Error
maxeGTi20 = max(abs((aGTi20 - 1)));   % Maximum Error
rmseGTi20 = sqrt(mseGTi20);% root mean squre error


msepTi1 = mean((apTi1 - 1).^2);   % Mean Squared Error
maxepTi1 = max(abs((apTi1 - 1)));   % Maximum Error
rmsepTi1 = sqrt(msepTi1);% root mean squre error

msepTi5 = mean((apTi5 - 1).^2);   % Mean Squared Error
maxepTi5 = max(abs((apTi5 - 1)));   % Maximum Error
rmsepTi5 = sqrt(msepTi5);% root mean squre error

msepTi10 = mean((apTi10 - 1).^2);   % Mean Squared Error
maxepTi10 = max(abs((apTi10 - 1)));   % Maximum Error
rmsepTi10 = sqrt(msepTi10);% root mean squre error

msepTi20 = mean((apTi20 - 1).^2);   % Mean Squared Error
maxepTi20 = max(abs((apTi20 - 1)));   % Maximum Error
rmsepTi20 = sqrt(msepTi20);% root mean squre error
%% 

%-----------5. Examination of the velocity profile at different downstream locations
% compare the results predicted by different models against simulation
% results

% For BP model, the start of the far wake position needs to be closer to
% the turbine than the proposed model predicts. The default setting for BP
% model is that the far wake starts at 2D. It is recommended to change that
% into 1D in the function, complete_wake_model_with_mixing2. In the section
% where it calculates the BP model, change 'Xipa = X-80*ones(n,1);' to 'Xipa = X-40*ones(n,1);'.

% calculate the velocity profile along the spanwise direction at the start
% of the far wake and x=5D
n200 = 445;

Y = xnwCt36(:,7);


[UnwCt36,UmnwCt36,UmnwGCt36,UmnwpaCt36,U200Ct36,Um200Ct36,Um200GCt36,Um200paCt36] = velocity_profile_calculator(Y,b4i1Ct36,nsCt36,sigma4iCt36,CmCt36,n200,b4i1GCt36,nsGCt36,sigma4iGCt36,CmGCt36,CcpCt36,D,Ct36,Uinf,xnwCt36,x200Ct36);
[UnwCt6259,UmnwCt6259,UmnwGCt6259,UmnwpaCt6259,U200Ct6259,Um200Ct6259,Um200GCt6259,Um200paCt6259] = velocity_profile_calculator(Y,b4i1Ct6259,nsCt6259,sigma4iCt6259,CmCt6259,n200,b4i1GCt6259,nsGCt6259,sigma4iGCt6259,CmGCt6259,CcpCt6259,D,Ct6259,Uinf,xnwB0d1Ct6259Ti10,x200B0d1Ct6259Ti10);
[UnwCt75,UmnwCt75,UmnwGCt75,UmnwpaCt75,U200Ct75,Um200Ct75,Um200GCt75,Um200paCt75] = velocity_profile_calculator(Y,b4i1Ct75,nsCt75,sigma4iCt75,CmCt75,n200,b4i1GCt75,nsGCt75,sigma4iGCt75,CmGCt75,CcpCt75,D,Ct75,Uinf,xnwCt75,x200Ct75);
[UnwCt8889,UmnwCt8889,UmnwGCt8889,UmnwpaCt8889,U200Ct8889,Um200Ct8889,Um200GCt8889,Um200paCt8889] = velocity_profile_calculator(Y,b4i1Ct8889,nsCt8889,sigma4iCt8889,CmCt8889,n200,b4i1GCt8889,nsGCt8889,sigma4iGCt8889,CmGCt8889,CcpCt8889,D,Ct8889,Uinf,xnwCt8889,x200Ct8889);

YB1 = xnwB1(:,7);
YB5 = xnwB5(:,7);
YB10 = xnwB10(:,7);
YB20 = xnwB20(:,7);
[UnwB1,UmnwB1,UmnwGB1,UmnwpaB1,U200B1,Um200B1,Um200GB1,Um200paB1] = velocity_profile_calculator(YB1,b4i1B1,nsB1,sigma4iB1,CmB1,n200,b4i1GB1,nsGB1,sigma4iGB1,CmGB1,CcpB1,D,Ct6259,Uinf,xnwB1,x200B1);
[UnwB5,UmnwB5,UmnwGB5,UmnwpaB5,U200B5,Um200B5,Um200GB5,Um200paB5] = velocity_profile_calculator(YB5,b4i1B5,nsB5,sigma4iB5,CmB5,n200,b4i1GB5,nsGB5,sigma4iGB5,CmGB5,CcpB5,D,Ct6259,Uinf,xnwB5,x200B5);
[UnwB10,UmnwB10,UmnwGB10,UmnwpaB10,U200B10,Um200B10,Um200GB10,Um200paB10] = velocity_profile_calculator(YB10,b4i1B10,nsB10,sigma4iB10,CmB10,n200,b4i1GB10,nsGB10,sigma4iGB10,CmGB10,CcpB10,D,Ct6259,Uinf,xnwB10,x200B10);
[UnwB20,UmnwB20,UmnwGB20,UmnwpaB20,U200B20,Um200B20,Um200GB20,Um200paB20] = velocity_profile_calculator(YB20,b4i1B20,nsB20,sigma4iB20,CmB20,n200,b4i1GB20,nsGB20,sigma4iGB20,CmGB20,CcpB20,D,Ct6259,Uinf,xnwB20,x200B20);


[UnwTi1,UmnwTi1,UmnwGTi1,UmnwpaTi1,U200Ti1,Um200Ti1,Um200GTi1,Um200paTi1] = velocity_profile_calculator(Y,b4i1Ti1,nsTi1,sigma4iTi1,CmTi1,n200,b4i1GTi1,nsGTi1,sigma4iGTi1,CmGTi1,CcpTi1,D,Ct6259,Uinf,xnwTi1,x200Ti1);
[UnwTi5,UmnwTi5,UmnwGTi5,UmnwpaTi5,U200Ti5,Um200Ti5,Um200GTi5,Um200paTi5] = velocity_profile_calculator(Y,b4i1Ti5,nsTi5,sigma4iTi5,CmTi5,n200,b4i1GTi5,nsGTi5,sigma4iGTi5,CmGTi5,CcpTi5,D,Ct6259,Uinf,xnwTi5,x200Ti5);
[UnwTi10,UmnwTi10,UmnwGTi10,UmnwpaTi10,U200Ti10,Um200Ti10,Um200GTi10,Um200paTi10] = velocity_profile_calculator(Y,b4i1Ti10,nsTi10,sigma4iTi10,CmTi10,n200,b4i1GTi10,nsGTi10,sigma4iGTi10,CmGTi10,CcpTi10,D,Ct6259,Uinf,xnwB0d1Ct6259Ti10,x200B0d1Ct6259Ti10);
[UnwTi20,UmnwTi20,UmnwGTi20,UmnwpaTi20,U200Ti20,Um200Ti20,Um200GTi20,Um200paTi20] = velocity_profile_calculator(Y,b4i1Ti20,nsTi20,sigma4iTi20,CmTi20,n200,b4i1GTi20,nsGTi20,sigma4iGTi20,CmGTi20,CcpTi20,D,Ct6259,Uinf,xnwTi20,x200Ti20);
%% 

% plot the model predicted veloicty profile agains the simulation
t = tiledlayout(4,2,'TileSpacing','Compact');
nexttile
plot(Y/D,UnwCt36,'color',[0.0,0.5412,0.8471],'LineWidth',2.0,'LineStyle','-');
hold on
plot(Y/D,UmnwCt36,'color',[1,0.7,0.0745],'LineWidth',2.0,'LineStyle','-.');
plot(Y/D,UmnwGCt36,'color',[0.849,0.105,0.226],'LineWidth',2.0,'LineStyle','--');
plot(Y/D,UmnwpaCt36,'color',[0.349,0.899,0.426],'LineWidth',2.0,'LineStyle','--');
% legend('Simulation','Proposed model ($\nu_{t_{sim}}$)','','','Fontsize',16,'box','off','interpreter','latex','Location', 'south');
title(['$\hat{x}=\hat{x}_{3}$'],'fontsize',18,'interpreter','latex');
text(0.7, 0.55, '$C_{t}=0.36$', 'FontSize', 16,'interpreter','latex');
ylim([0.5,1.05]);
xlim([-2,2]);
ylabel('$\hat{U}$','fontsize',16,'interpreter','latex');
% xlabel('$\hat{y}$','fontsize',18,'interpreter','latex');
set(gca,'XTick', [],'Fontsize',16);

nexttile
plot(Y/D,U200Ct36,'color',[0.0,0.5412,0.8471],'LineWidth',2.0,'LineStyle','-');
hold on
plot(Y/D,Um200Ct36,'color',[1,0.7,0.0745],'LineWidth',2.0,'LineStyle','-.');
plot(Y/D,Um200GCt36,'color',[0.849,0.105,0.226],'LineWidth',2.0,'LineStyle','--');
plot(Y/D,Um200paCt36,'color',[0.349,0.899,0.426],'LineWidth',2.0,'LineStyle','--');
% legend('','','Proposed model ($\nu_{t_{model}}$)','BP model','Fontsize',16,'box','off','interpreter','latex','Location', 'south');
title(['$\hat{x}=5$'],'fontsize',18,'interpreter','latex');
text(0.7, 0.55, '$C_{t}=0.36$', 'FontSize', 16,'interpreter','latex');
ylim([0.5,1.05]);
xlim([-2,2]);
% ylabel('$\hat{U}$','fontsize',18,'interpreter','latex');
% xlabel('$\hat{y}$','fontsize',18,'interpreter','latex');
set(gca,'XTick', [],'YTick', [],'Fontsize',16);


nexttile
plot(Y/D,UnwCt6259,'color',[0.0,0.5412,0.8471],'LineWidth',2.0,'LineStyle','-');
hold on
plot(Y/D,UmnwCt6259,'color',[1,0.7,0.0745],'LineWidth',2.0,'LineStyle','-.');
plot(Y/D,UmnwGCt6259,'color',[0.849,0.105,0.226],'LineWidth',2.0,'LineStyle','--');
plot(Y/D,UmnwpaCt6259,'color',[0.349,0.899,0.426],'LineWidth',2.0,'LineStyle','--');
% legend('Simulation','Proposed model ($\nu_{t_{sim}}$)','','','Fontsize',16,'box','off','interpreter','latex');
% title(['$\hat{x}=\hat{x}_{3}$'],'fontsize',18,'interpreter','latex');
text(0.4, 0.55, '$C_{t}=0.6259$', 'FontSize', 16,'interpreter','latex');
ylim([0.5,1.05]);
xlim([-2,2]);
ylabel('$\hat{U}$','fontsize',18,'interpreter','latex');
% xlabel('$\hat{y}$','fontsize',18,'interpreter','latex');
set(gca,'XTick', [],'Fontsize',16);

nexttile
plot(Y/D,U200Ct6259,'color',[0.0,0.5412,0.8471],'LineWidth',2.0,'LineStyle','-');
hold on
plot(Y/D,Um200Ct6259,'color',[1,0.7,0.0745],'LineWidth',2.0,'LineStyle','-.');
plot(Y/D,Um200GCt6259,'color',[0.849,0.105,0.226],'LineWidth',2.0,'LineStyle','--');
plot(Y/D,Um200paCt6259,'color',[0.349,0.899,0.426],'LineWidth',2.0,'LineStyle','--');
% legend('Simulation','Proposed model ($\nu_{t_{sim}}$)','Proposed model ($\nu_{t_{model}}$)','BP model','Fontsize',16,'box','off','interpreter','latex');
% title(['$\hat{x}=5$'],'fontsize',18,'interpreter','latex');
text(0.4, 0.55, '$C_{t}=0.6259$', 'FontSize', 16,'interpreter','latex');
ylim([0.5,1.05]);
xlim([-2,2]);
% ylabel('$\hat{U}$','fontsize',18,'interpreter','latex');
% xlabel('$\hat{y}$','fontsize',18,'interpreter','latex');
set(gca,'XTick', [],'YTick', [],'Fontsize',16);


nexttile
plot(Y/D,UnwCt75,'color',[0.0,0.5412,0.8471],'LineWidth',2.0,'LineStyle','-');
hold on
plot(Y/D,UmnwCt75,'color',[1,0.7,0.0745],'LineWidth',2.0,'LineStyle','-.');
plot(Y/D,UmnwGCt75,'color',[0.849,0.105,0.226],'LineWidth',2.0,'LineStyle','--');
plot(Y/D,UmnwpaCt75,'color',[0.349,0.899,0.426],'LineWidth',2.0,'LineStyle','--');
% legend('Simulation','Proposed model ($\nu_{t_{sim}}$)','Proposed model ($\nu_{t_{model}}$)','BP model','Fontsize',18,'box','off','interpreter','latex');
% title(['$\hat{x}=\hat{x}_{3}$'],'fontsize',18,'interpreter','latex');
text(0.7, 0.55, '$C_{t}=0.75$', 'FontSize', 16,'interpreter','latex');
ylim([0.5,1.05]);
xlim([-2,2]);
ylabel('$\hat{U}$','fontsize',18,'interpreter','latex');
% xlabel('$\hat{y}$','fontsize',18,'interpreter','latex');
set(gca,'XTick', [],'Fontsize',16);

nexttile
plot(Y/D,U200Ct75,'color',[0.0,0.5412,0.8471],'LineWidth',2.0,'LineStyle','-');
hold on
plot(Y/D,Um200Ct75,'color',[1,0.7,0.0745],'LineWidth',2.0,'LineStyle','-.');
plot(Y/D,Um200GCt75,'color',[0.849,0.105,0.226],'LineWidth',2.0,'LineStyle','--');
plot(Y/D,Um200paCt75,'color',[0.349,0.899,0.426],'LineWidth',2.0,'LineStyle','--');
% legend('Simulation','Proposed model ($\nu_{t_{sim}}$)','Proposed model ($\nu_{t_{model}}$)','BP model','Fontsize',18,'box','off','interpreter','latex');
% title(['$\hat{x}=5$'],'fontsize',18,'interpreter','latex');
text(0.7, 0.55, '$C_{t}=0.75$', 'FontSize', 16,'interpreter','latex');
ylim([0.5,1.05]);
xlim([-2,2]);
% ylabel('$\hat{U}$','fontsize',18,'interpreter','latex');
% xlabel('$\hat{y}$','fontsize',18,'interpreter','latex');
set(gca,'XTick', [],'YTick', [],'Fontsize',16);

nexttile
plot(Y/D,UnwCt8889,'color',[0.0,0.5412,0.8471],'LineWidth',2.0,'LineStyle','-');
hold on
plot(Y/D,UmnwCt8889,'color',[1,0.7,0.0745],'LineWidth',2.0,'LineStyle','-.');
plot(Y/D,UmnwGCt8889,'color',[0.849,0.105,0.226],'LineWidth',2.0,'LineStyle','--');
plot(Y/D,UmnwpaCt8889,'color',[0.349,0.899,0.426],'LineWidth',2.0,'LineStyle','--');
% legend('Simulation','Proposed model ($\nu_{t_{sim}}$)','Proposed model ($\nu_{t_{model}}$)','BP model','Fontsize',18,'box','off','interpreter','latex');
% title(['$\hat{x}=\hat{x}_{3}$'],'fontsize',18,'interpreter','latex');
text(0.4, 0.55, '$C_{t}=0.8889$', 'FontSize', 16,'interpreter','latex');
ylim([0.5,1.05]);
xlim([-2,2]);
ylabel('$\hat{U}$','fontsize',18,'interpreter','latex');
xlabel('$\hat{y}$','fontsize',18,'interpreter','latex');
set(gca,'Fontsize',16);

nexttile
plot(Y/D,U200Ct8889,'color',[0.0,0.5412,0.8471],'LineWidth',2.0,'LineStyle','-');
hold on
plot(Y/D,Um200Ct8889,'color',[1,0.7,0.0745],'LineWidth',2.0,'LineStyle','-.');
plot(Y/D,Um200GCt8889,'color',[0.849,0.105,0.226],'LineWidth',2.0,'LineStyle','--');
plot(Y/D,Um200paCt8889,'color',[0.349,0.899,0.426],'LineWidth',2.0,'LineStyle','--');
legend('Simulation','Proposed model ($\nu_{t_{sim}}$)','Proposed model ($\nu_{t_{model}}$)','BP model','Fontsize',18,'box','off','interpreter','latex','location','eastoutside');
% title(['$\hat{x}=5$'],'fontsize',18,'interpreter','latex');
text(0.4, 0.55, '$C_{t}=0.8889$', 'FontSize', 16,'interpreter','latex');
ylim([0.5,1.05]);
xlim([-2,2]);
% ylabel('$\hat{U}$','fontsize',18,'interpreter','latex');
xlabel('$\hat{y}$','fontsize',18,'interpreter','latex');
set(gca,'YTick', [],'Fontsize',16);

   x0 = 10;
   y0 = 10;
   width = 1120;
   height = 1200;
   set(gcf,'position',[x0,y0,width,height]);







%% 






t = tiledlayout(4,2,'TileSpacing','Compact');
nexttile
plot(YB1/D,UnwB1,'color',[0.0,0.5412,0.8471],'LineWidth',2.0,'LineStyle','-');
hold on
plot(YB1/D,UmnwB1,'color',[1,0.7,0.0745],'LineWidth',2.0,'LineStyle','-.');
plot(YB1/D,UmnwGB1,'color',[0.849,0.105,0.226],'LineWidth',2.0,'LineStyle','--');
plot(YB1/D,UmnwpaB1,'color',[0.349,0.899,0.426],'LineWidth',2.0,'LineStyle','--');
% legend('Simulation','Proposed model ($\nu_{t_{sim}}$)','','','Fontsize',16,'box','off','interpreter','latex','Location', 'south');
title(['$\hat{x}=\hat{x}_{3}$'],'fontsize',18,'interpreter','latex');
text(0.75, 0.55, '$B=1\%$', 'FontSize', 16,'interpreter','latex');
ylim([0.5,1.05]);
xlim([-2,2]);
ylabel('$\hat{U}$','fontsize',16,'interpreter','latex');
% xlabel('$\hat{y}$','fontsize',18,'interpreter','latex');
set(gca,'XTick', [],'Fontsize',16);

nexttile
plot(YB1/D,U200B1,'color',[0.0,0.5412,0.8471],'LineWidth',2.0,'LineStyle','-');
hold on
plot(YB1/D,Um200B1,'color',[1,0.7,0.0745],'LineWidth',2.0,'LineStyle','-.');
plot(YB1/D,Um200GB1,'color',[0.849,0.105,0.226],'LineWidth',2.0,'LineStyle','--');
plot(YB1/D,Um200paB1,'color',[0.349,0.899,0.426],'LineWidth',2.0,'LineStyle','--');
% legend('','','Proposed model ($\nu_{t_{model}}$)','BP model','Fontsize',16,'box','off','interpreter','latex','Location', 'south');
title(['$\hat{x}=5$'],'fontsize',18,'interpreter','latex');
text(0.75, 0.55, '$B=1\%$', 'FontSize', 16,'interpreter','latex');
ylim([0.5,1.05]);
xlim([-2,2]);
% ylabel('$\hat{U}$','fontsize',18,'interpreter','latex');
% xlabel('$\hat{y}$','fontsize',18,'interpreter','latex');
set(gca,'XTick', [],'YTick', [],'Fontsize',16);


nexttile
plot(YB5/D,UnwB5,'color',[0.0,0.5412,0.8471],'LineWidth',2.0,'LineStyle','-');
hold on
plot(YB5/D,UmnwB5,'color',[1,0.7,0.0745],'LineWidth',2.0,'LineStyle','-.');
plot(YB5/D,UmnwGB5,'color',[0.849,0.105,0.226],'LineWidth',2.0,'LineStyle','--');
plot(YB5/D,UmnwpaB5,'color',[0.349,0.899,0.426],'LineWidth',2.0,'LineStyle','--');
% legend('Simulation','Proposed model ($\nu_{t_{sim}}$)','Proposed model ($\nu_{t_{model}}$)','BP model','Fontsize',18,'box','off','interpreter','latex');
% title(['$\hat{x}=\hat{x}_{3}$'],'fontsize',18,'interpreter','latex');
text(0.75, 0.55, '$B=5\%$', 'FontSize', 16,'interpreter','latex');
ylim([0.5,1.05]);
xlim([-2,2]);
ylabel('$\hat{U}$','fontsize',18,'interpreter','latex');
% xlabel('$\hat{y}$','fontsize',18,'interpreter','latex');
set(gca,'XTick', [],'Fontsize',16);

nexttile
plot(YB5/D,U200B5,'color',[0.0,0.5412,0.8471],'LineWidth',2.0,'LineStyle','-');
hold on
plot(YB5/D,Um200B5,'color',[1,0.7,0.0745],'LineWidth',2.0,'LineStyle','-.');
plot(YB5/D,Um200GB5,'color',[0.849,0.105,0.226],'LineWidth',2.0,'LineStyle','--');
plot(YB5/D,Um200paB5,'color',[0.349,0.899,0.426],'LineWidth',2.0,'LineStyle','--');
% legend('Simulation','Proposed model ($\nu_{t_{sim}}$)','','','Fontsize',16,'box','off','interpreter','latex');
% title(['$\hat{x}=5$'],'fontsize',18,'interpreter','latex');
text(0.75, 0.55, '$B=5\%$', 'FontSize', 16,'interpreter','latex');
ylim([0.5,1.05]);
xlim([-2,2]);
% ylabel('$\hat{U}$','fontsize',18,'interpreter','latex');
% xlabel('$\hat{y}$','fontsize',18,'interpreter','latex');
set(gca,'XTick', [],'YTick', [],'Fontsize',16);


nexttile
plot(YB10/D,UnwB10,'color',[0.0,0.5412,0.8471],'LineWidth',2.0,'LineStyle','-');
hold on
plot(YB10/D,UmnwB10,'color',[1,0.7,0.0745],'LineWidth',2.0,'LineStyle','-.');
plot(YB10/D,UmnwGB10,'color',[0.849,0.105,0.226],'LineWidth',2.0,'LineStyle','--');
plot(YB10/D,UmnwpaB10,'color',[0.349,0.899,0.426],'LineWidth',2.0,'LineStyle','--');
% legend('Simulation','Proposed model ($\nu_{t_{sim}}$)','Proposed model ($\nu_{t_{model}}$)','BP model','Fontsize',18,'box','off','interpreter','latex');
% title(['$\hat{x}=\hat{x}_{3}$'],'fontsize',18,'interpreter','latex');
text(0.65, 0.55, '$B=10\%$', 'FontSize', 16,'interpreter','latex');
xline(1.375);
xline(-1.375);
ylim([0.5,1.05]);
xlim([-2,2]);
ylabel('$\hat{U}$','fontsize',18,'interpreter','latex');
% xlabel('$\hat{y}$','fontsize',18,'interpreter','latex');
set(gca,'XTick', [],'Fontsize',16);

nexttile
plot(YB10/D,U200B10,'color',[0.0,0.5412,0.8471],'LineWidth',2.0,'LineStyle','-');
hold on
plot(YB10/D,Um200B10,'color',[1,0.7,0.0745],'LineWidth',2.0,'LineStyle','-.');
plot(YB10/D,Um200GB10,'color',[0.849,0.105,0.226],'LineWidth',2.0,'LineStyle','--');
plot(YB10/D,Um200paB10,'color',[0.349,0.899,0.426],'LineWidth',2.0,'LineStyle','--');
% legend('Simulation','Proposed model ($\nu_{t_{sim}}$)','Proposed model ($\nu_{t_{model}}$)','BP model','Fontsize',18,'box','off','interpreter','latex');
% title(['$\hat{x}=5$'],'fontsize',18,'interpreter','latex');
xline(1.375);
xline(-1.375);
text(0.65, 0.55, '$B=10\%$', 'FontSize', 16,'interpreter','latex');
ylim([0.5,1.05]);
xlim([-2,2]);
% ylabel('$\hat{U}$','fontsize',18,'interpreter','latex');
% xlabel('$\hat{y}$','fontsize',18,'interpreter','latex');
set(gca,'XTick', [],'YTick', [],'Fontsize',16);

nexttile
plot(YB20/D,UnwB20,'color',[0.0,0.5412,0.8471],'LineWidth',2.0,'LineStyle','-');
hold on
plot(YB20/D,UmnwB20,'color',[1,0.7,0.0745],'LineWidth',2.0,'LineStyle','-.');
plot(YB20/D,UmnwGB20,'color',[0.849,0.105,0.226],'LineWidth',2.0,'LineStyle','--');
plot(YB20/D,UmnwpaB20,'color',[0.349,0.899,0.426],'LineWidth',2.0,'LineStyle','--');
% legend('Simulation','Proposed model ($\nu_{t_{sim}}$)','Proposed model ($\nu_{t_{model}}$)','BP model','Fontsize',18,'box','off','interpreter','latex');
% title(['$\hat{x}=\hat{x}_{3}$'],'fontsize',18,'interpreter','latex');
text(0.65, 0.55, '$B=20\%$', 'FontSize', 16,'interpreter','latex');
xline(1);
xline(-1);
ylim([0.5,1.05]);
xlim([-2,2]);
ylabel('$\hat{U}$','fontsize',18,'interpreter','latex');
xlabel('$\hat{y}$','fontsize',18,'interpreter','latex');
set(gca,'Fontsize',16);

nexttile
plot(YB20/D,U200B20,'color',[0.0,0.5412,0.8471],'LineWidth',2.0,'LineStyle','-');
hold on
plot(YB20/D,Um200B20,'color',[1,0.7,0.0745],'LineWidth',2.0,'LineStyle','-.');
plot(YB20/D,Um200GB20,'color',[0.849,0.105,0.226],'LineWidth',2.0,'LineStyle','--');
plot(YB20/D,Um200paB20,'color',[0.349,0.899,0.426],'LineWidth',2.0,'LineStyle','--');
xline(1);
xline(-1);
legend('Simulation','Proposed model ($\nu_{t_{sim}}$)','Proposed model ($\nu_{t_{model}}$)','BP model','Fontsize',18,'box','off','interpreter','latex','location','eastoutside');
% title(['$\hat{x}=5$'],'fontsize',18,'interpreter','latex');
text(0.65, 0.55, '$B=20\%$', 'FontSize', 16,'interpreter','latex');
ylim([0.5,1.05]);
xlim([-2,2]);
% ylabel('$\hat{U}$','fontsize',18,'interpreter','latex');
xlabel('$\hat{y}$','fontsize',18,'interpreter','latex');
set(gca,'YTick', [],'Fontsize',16);

   x0 = 10;
   y0 = 10;
   width = 1120;
   height = 1200;
   set(gcf,'position',[x0,y0,width,height]);










%% 



 
t = tiledlayout(4,2,'TileSpacing','Compact');
nexttile
plot(Y/D,UnwTi1,'color',[0.0,0.5412,0.8471],'LineWidth',2.0,'LineStyle','-');
hold on
plot(Y/D,UmnwTi1,'color',[1,0.7,0.0745],'LineWidth',2.0,'LineStyle','-.');
plot(Y/D,UmnwGTi1,'color',[0.849,0.105,0.226],'LineWidth',2.0,'LineStyle','--');
plot(Y/D,UmnwpaTi1,'color',[0.349,0.899,0.426],'LineWidth',2.0,'LineStyle','--');
% legend('Simulation','','','','Fontsize',16,'box','off','interpreter','latex','Location', 'best');
title(['$\hat{x}=\hat{x}_{3}$'],'fontsize',18,'interpreter','latex');
text(0.75, 0.55, '$Ti=1\%$', 'FontSize', 16,'interpreter','latex');
ylim([0.5,1.05]);
xlim([-2,2]);
ylabel('$\hat{U}$','fontsize',16,'interpreter','latex');
% xlabel('$\hat{y}$','fontsize',18,'interpreter','latex');
set(gca,'XTick', [],'Fontsize',16);

nexttile
plot(Y/D,U200Ti1,'color',[0.0,0.5412,0.8471],'LineWidth',2.0,'LineStyle','-');
hold on
plot(Y/D,Um200Ti1,'color',[1,0.7,0.0745],'LineWidth',2.0,'LineStyle','-.');
plot(Y/D,Um200GTi1,'color',[0.849,0.105,0.226],'LineWidth',2.0,'LineStyle','--');
plot(Y/D,Um200paTi1,'color',[0.349,0.899,0.426],'LineWidth',2.0,'LineStyle','--');
% legend('Simulation','','','','Fontsize',16,'box','off','interpreter','latex','Location', 'best','NumColumns', 2);
title(['$\hat{x}=5$'],'fontsize',18,'interpreter','latex');
text(0.75, 0.55, '$Ti=1\%$', 'FontSize', 16,'interpreter','latex');
ylim([0.5,1.05]);
xlim([-2,2]);
% ylabel('$\hat{U}$','fontsize',18,'interpreter','latex');
% xlabel('$\hat{y}$','fontsize',18,'interpreter','latex');
set(gca,'XTick', [],'YTick', [],'Fontsize',16);


nexttile
plot(Y/D,UnwTi5,'color',[0.0,0.5412,0.8471],'LineWidth',2.0,'LineStyle','-');
hold on
plot(Y/D,UmnwTi5,'color',[1,0.7,0.0745],'LineWidth',2.0,'LineStyle','-.');
plot(Y/D,UmnwGTi5,'color',[0.849,0.105,0.226],'LineWidth',2.0,'LineStyle','--');
plot(Y/D,UmnwpaTi5,'color',[0.349,0.899,0.426],'LineWidth',2.0,'LineStyle','--');
% legend('','','Proposed model ($\nu_{t_{model}}$)','','Fontsize',16,'box','off','interpreter','latex','Location', 'best');
% title(['$\hat{x}=\hat{x}_{3}$'],'fontsize',18,'interpreter','latex');
text(0.75, 0.55, '$Ti=5\%$', 'FontSize', 16,'interpreter','latex');
ylim([0.5,1.05]);
xlim([-2,2]);
ylabel('$\hat{U}$','fontsize',18,'interpreter','latex');
% xlabel('$\hat{y}$','fontsize',18,'interpreter','latex');
set(gca,'XTick', [],'Fontsize',16);

nexttile
plot(Y/D,U200Ti5,'color',[0.0,0.5412,0.8471],'LineWidth',2.0,'LineStyle','-');
hold on
plot(Y/D,Um200Ti5,'color',[1,0.7,0.0745],'LineWidth',2.0,'LineStyle','-.');
plot(Y/D,Um200GTi5,'color',[0.849,0.105,0.226],'LineWidth',2.0,'LineStyle','--');
plot(Y/D,Um200paTi5,'color',[0.349,0.899,0.426],'LineWidth',2.0,'LineStyle','--');
% legend('','Proposed model ($\nu_{t_{sim}}$)','','','Fontsize',16,'box','off','interpreter','latex','Location', 'best');
% title(['$\hat{x}=5$'],'fontsize',18,'interpreter','latex');
text(0.75, 0.55, '$Ti=5\%$', 'FontSize', 16,'interpreter','latex');
ylim([0.5,1.05]);
xlim([-2,2]);
% ylabel('$\hat{U}$','fontsize',18,'interpreter','latex');
% xlabel('$\hat{y}$','fontsize',18,'interpreter','latex');
set(gca,'XTick', [],'YTick', [],'Fontsize',16);


nexttile
plot(Y/D,UnwTi10,'color',[0.0,0.5412,0.8471],'LineWidth',2.0,'LineStyle','-');
hold on
plot(Y/D,UmnwTi10,'color',[1,0.7,0.0745],'LineWidth',2.0,'LineStyle','-.');
plot(Y/D,UmnwGTi10,'color',[0.849,0.105,0.226],'LineWidth',2.0,'LineStyle','--');
plot(Y/D,UmnwpaTi10,'color',[0.349,0.899,0.426],'LineWidth',2.0,'LineStyle','--');
% legend('Simulation','Proposed model ($\nu_{t_{sim}}$)','Proposed model ($\nu_{t_{model}}$)','BP model','Fontsize',18,'box','off','interpreter','latex');
% title(['$\hat{x}=\hat{x}_{3}$'],'fontsize',18,'interpreter','latex');
text(0.65, 0.55, '$Ti=10\%$', 'FontSize', 16,'interpreter','latex');
ylim([0.5,1.05]);
xlim([-2,2]);
ylabel('$\hat{U}$','fontsize',18,'interpreter','latex');
% xlabel('$\hat{y}$','fontsize',18,'interpreter','latex');
set(gca,'XTick', [],'Fontsize',16);

nexttile
plot(Y/D,U200Ti10,'color',[0.0,0.5412,0.8471],'LineWidth',2.0,'LineStyle','-');
hold on
plot(Y/D,Um200Ti10,'color',[1,0.7,0.0745],'LineWidth',2.0,'LineStyle','-.');
plot(Y/D,Um200GTi10,'color',[0.849,0.105,0.226],'LineWidth',2.0,'LineStyle','--');
plot(Y/D,Um200paTi10,'color',[0.349,0.899,0.426],'LineWidth',2.0,'LineStyle','--');
% legend('','','Proposed model ($\nu_{t_{model}}$)','','Fontsize',16,'box','off','interpreter','latex');
% title(['$\hat{x}=5$'],'fontsize',18,'interpreter','latex');
text(0.65, 0.55, '$Ti=10\%$', 'FontSize', 16,'interpreter','latex');
ylim([0.5,1.05]);
xlim([-2,2]);
% ylabel('$\hat{U}$','fontsize',18,'interpreter','latex');
% xlabel('$\hat{y}$','fontsize',18,'interpreter','latex');
set(gca,'XTick', [],'YTick', [],'Fontsize',16);

nexttile
plot(Y/D,UnwTi20,'color',[0.0,0.5412,0.8471],'LineWidth',2.0,'LineStyle','-');
hold on
plot(Y/D,UmnwTi20,'color',[1,0.7,0.0745],'LineWidth',2.0,'LineStyle','-.');
plot(Y/D,UmnwGTi20,'color',[0.849,0.105,0.226],'LineWidth',2.0,'LineStyle','--');
plot(Y/D,UmnwpaTi20,'color',[0.349,0.899,0.426],'LineWidth',2.0,'LineStyle','--');
% legend('Simulation','Proposed model ($\nu_{t_{sim}}$)','Proposed model ($\nu_{t_{model}}$)','BP model','Fontsize',18,'box','off','interpreter','latex');
% title(['$\hat{x}=\hat{x}_{3}$'],'fontsize',18,'interpreter','latex');
text(0.65, 0.55, '$Ti=20\%$', 'FontSize', 16,'interpreter','latex');
ylim([0.5,1.05]);
xlim([-2,2]);
ylabel('$\hat{U}$','fontsize',18,'interpreter','latex');
xlabel('$\hat{y}$','fontsize',18,'interpreter','latex');
set(gca,'Fontsize',16);

nexttile
plot(Y/D,U200Ti20,'color',[0.0,0.5412,0.8471],'LineWidth',2.0,'LineStyle','-');
hold on
plot(Y/D,Um200Ti20,'color',[1,0.7,0.0745],'LineWidth',2.0,'LineStyle','-.');
plot(Y/D,Um200GTi20,'color',[0.849,0.105,0.226],'LineWidth',2.0,'LineStyle','--');
plot(Y/D,Um200paTi20,'color',[0.349,0.899,0.426],'LineWidth',2.0,'LineStyle','--');
legend('Simulation','Proposed model ($\nu_{t_{sim}}$)','Proposed model ($\nu_{t_{model}}$)','BP model','Fontsize',18,'box','off','interpreter','latex','location','eastoutside');
% title(['$\hat{x}=5$'],'fontsize',18,'interpreter','latex');
text(0.65, 0.55, '$Ti=20\%$', 'FontSize', 16,'interpreter','latex');
ylim([0.5,1.05]);
xlim([-2,2]);
% ylabel('$\hat{U}$','fontsize',18,'interpreter','latex');
xlabel('$\hat{y}$','fontsize',18,'interpreter','latex');
set(gca,'YTick', [],'Fontsize',16);

   x0 = 10;
   y0 = 10;
   width = 1120;
   height = 1200;
   set(gcf,'position',[x0,y0,width,height]);