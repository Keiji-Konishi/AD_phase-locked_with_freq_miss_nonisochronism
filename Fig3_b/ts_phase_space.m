clear
%
global t_start K omega1 omega2 b;
%
%== Parameters ==
omega_bar=10.0;
Delta=3.0;
b=1.5*pi; 
%
tau=0.40;       %-- Delay --
K=1.5;          %-- Coupling Strength --
%
t_max=230;     %-- Final time --
t_steady=200;  %-- Steady state --
t_start=5;     %-- Start time to couple --
%
omega1=omega_bar+Delta/2;
omega2=omega_bar-Delta/2;
%
%
% ############## Numerical Integration #################
%
for j=1:4
x0(j)=3.0*(2*rand(1)-1); %-- random initial states 
end
opts=ddeset('RelTol',1e-4,'AbsTol',1e-4); %-- error
sol=dde23(@osci_SL_b,tau,x0,[0,t_max],opts);
%
%
% ############### Time series data #################
ts_data(:,1)=sol.x;
for i=1:4
    ts_data(:,i+1)=sol.y(i,:);       % x_i
end
%
% ############### From arg Z_1 =0 #################
[row,col] = find(ts_data(:,1)>t_steady & ts_data(:,2)>0 & abs(ts_data(:,4))<1e-3, 1);
ts_data_steady=ts_data(row(1):end,:);
%
save ts_data_steady_Omega10_Delta30_K15_tau40_b15pi.dat ts_data_steady -ascii;