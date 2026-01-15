function y=osci_SL_b(t,x,Z)
%
global t_start K omega1 omega2 b;
%
xlag=Z(:,1); %-- \ve{x}(t-tau)
%
y=zeros(4,1);
%
% x(1): Z1_R
% X(2): Z2_R
% x(3): Z1_I
% X(4): Z2_I
%
% xlag(1): Z1_R_tau
% Xlag(2): Z2_R_tau
% xlag(3): Z1_I_tau
% X;ag(4): Z2_I_tau

%
    if (t<t_start)
        u=[0;0;0;0];
    else
        u=K*([xlag(2);xlag(1);xlag(4);xlag(3)]-[x(1);x(2);x(3);x(4)]);
    end
%
%
    y(1)=x(1)-omega1*x(3)-(x(1)^2+x(3)^2)*(x(1)-b*x(3))+u(1);
    y(2)=x(2)-omega2*x(4)-(x(2)^2+x(4)^2)*(x(2)-b*x(4))+u(2);
    y(3)=omega1*x(1)+x(3)-(x(1)^2+x(3)^2)*(b*x(1)+x(3))+u(3);
    y(4)=omega2*x(2)+x(4)-(x(2)^2+x(4)^2)*(b*x(2)+x(4))+u(4);
%
end
    