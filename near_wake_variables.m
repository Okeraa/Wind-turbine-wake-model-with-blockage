% this script calculates the cumulative rss, the difference between rss and
% pressure gradient and near wake position curve

% function [ss,S,nwcl,Snw,xspmax,xSrss] = near_wake_variables(B,rss,P,X,D,Ct,Uinf,xnwm)
% 
% 
% rss = rss*D/(Uinf^2);% nondimensionalise
% P = P*D/(Uinf^2);% nondimensionalise
% 
% n = length(rss);
% ss = zeros(n,1);
% S = zeros(n,1);
% 
% %     Snw=((1-B)*Ct/2)*exp(-xnwm/D); % analytical model starting point
%         Snw=(Ct/2)*exp(-xnwm/D); % analytical model starting point
% 
% nwcl = rss-P; % difference
% 
% 
% 
% for i = 1:n
% %     S(i)=((1-B)*Ct/2)*exp(-X(i)/D); % analytical model
%         S(i)=(Ct/2)*exp(-X(i)/D); % analytical model
% end
% 
% ss(1) = rss(1);
% for i =1:n-1
% 
%     ss(i+1)=ss(i)+rss(i)*(X(i+1)-X(i))/D; % cummulative energy transport
% 
% end
% 
% 
% 
% nsp = find(nwcl == max(nwcl(94:end)) );% find the corresponding array location of near wake
% xspmax = X(nsp); % find where the maximum difference between the shear and the pressure is
% 
% Srss = abs(ss-rss);
% 
% nSrss = find(Srss == min(Srss(134:end) ));
% xSrss = X(nSrss);
% 
% end


%% 


function [ss,S] = near_wake_variables(rss,X,D,Ct,Uinf,B,k)


rss = rss*D/(Uinf^2);% nondimensionalise


n = length(rss);
ss = zeros(n,1);
S = zeros(n,1);




for i = 1:n
%     S(i)=((1-B)*Ct/2)*exp(-X(i)/D); % analytical model
%         S(i)=(sqrt(1-B)*Ct/2)*exp(-X(i)/(k*D)); % analytical model
        S(i)=(1*(1-B)*Ct/2)*exp(-X(i)/(k*D)); % analytical model
%                 S(i)=(0.3794)*exp(-X(i)/(10*D)); % analytical model
%         S(i)=(Ct/2)*exp(-X(i)/D); % analytical model
end

ss(1) = rss(1);
for i =1:n-1

    ss(i+1)=ss(i)+rss(i)*(X(i+1)-X(i))/D; % cummulative energy transport

end



end
