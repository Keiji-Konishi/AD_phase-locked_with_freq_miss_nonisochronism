%
%===============================
% Phase locked state vs.tau with stability 
%===============================
clear 
%
%% == Omega_bar, Delta ==
Omega_bar=10; Delta=3.8;
%
Omega1=Omega_bar+Delta/2;
Omega2=Omega_bar-Delta/2;
%%== K ==
K=4.0;
%%== b ==
b=2.5*pi;
%% == tau ==
tau_min=0.0; tau_max=0.5; tau_number=1000;
%% == Omega_min_max_number, phi_min_max, R_min_max ==
Omega_min=0.5*Omega_bar; Omega_max=1.5*Omega_bar; Omega_number=10;
phi_min=0; phi_max=pi; phi_number=10;
R_min=0; R_max=5; R_number=10;

%== initial condition range ==
x0_1_min=Omega_min; x0_1_max=Omega_max;         %== Omega ==%
Delta_x0_1=(Omega_max-Omega_min)/Omega_number;   
x0_2_min=phi_min;  x0_2_max=phi_max;            %== phi ==%
Delta_x0_2=(phi_max-phi_min)/phi_number;  
x0_3_min=R_min;    x0_3_max=R_max;              %== R=R2/R1 ==%
Delta_x0_3=(R_max-R_min)/R_number;  

%== option ==
options=optimoptions(@fsolve,'Display','off','OptimalityTolerance',1e-9,'FunctionTolerance',1e-9,'StepTolerance',1e-9); 
tau_R12_Omega_phi=-100*ones(3000,9);
past_Omege=zeros(1,100);
past_phi=zeros(1,100);
past_R=zeros(1,100);

M = 20;%the discretization index (larger M=> smaller error%

%== tau is varied ==
ii=1;
for tau=tau_min:(tau_max-tau_min)/tau_number:tau_max
%
para(1)=Omega1; para(2)=Omega2;
para(3)=tau; para(4)=K; para(5)=b;
%
fun = @(x)function_chara_b(x,para);
%
    jj=0;
    %== initial condition ==
    for x0_1=x0_1_max:-Delta_x0_1:x0_1_min
        for x0_2=x0_2_max:-Delta_x0_2:x0_2_min
            for x0_3=x0_3_max:-Delta_x0_3:x0_3_min
%
            %== Fsolve  ==
            x0=[x0_1; x0_2; x0_3];
    		[x,er]=fsolve(fun,x0,options);
%
            Omega=x(1); phi=x(2); R=x(3); 
%
            flag=0;
            for j=1:jj
                if ( abs(Omega - past_Omege(j)) < 1e-6 && abs(phi-past_phi(j)) < 1e-6 && abs(R-past_R(j)) < 1e-6) 
                    flag=1;
                end
            end
%
            if ( abs(er(1)) < 1e-9 && abs(er(2)) < 1e-9 && abs(er(3)) < 1e-9 && flag==0)
%               
                jj=jj+1;
                past_Omege(jj)=Omega;
                past_phi(jj)=phi;
                past_R(jj)=R;
%                    
% -- R_1,2 --
                R1_2=1-K+K*R*cos(phi-Omega*tau);
                R2_2=1-K+K*(1/R)*cos(phi+Omega*tau);
%
                if ( R > 0 && R1_2 > 0 && R2_2 > 0)
%
                    R1=sqrt(R1_2); R2=sqrt(R2_2); 
                    par_eig = [b,K,tau,Omega,phi,R1,R2];
                    [lambda,MM] = eigAM('SL_N2_eigAM',par_eig,M);
%
                    if max(real(lambda)) < 1.0e-6   % avoid zero root
%
%                   ==== stable ===
                    tau_R12_Omega_phi(ii,1)=tau;
                    tau_R12_Omega_phi(ii,2)=R1;
                    tau_R12_Omega_phi(ii,3)=-1;
                    tau_R12_Omega_phi(ii,4)=R2;
                    tau_R12_Omega_phi(ii,5)=-1;
                    tau_R12_Omega_phi(ii,6)=Omega;
                    tau_R12_Omega_phi(ii,7)=-1;
                    tau_R12_Omega_phi(ii,8)=mod(phi,2*pi);
                    tau_R12_Omega_phi(ii,9)=-1;
                    ii=ii+1;
%
                    else
%
%                   ==== unstable ===
                    tau_R12_Omega_phi(ii,1)=tau;
                    tau_R12_Omega_phi(ii,2)=-1;
                    tau_R12_Omega_phi(ii,3)=R1;
                    tau_R12_Omega_phi(ii,4)=-1;
                    tau_R12_Omega_phi(ii,5)=R2;
                    tau_R12_Omega_phi(ii,6)=-1;
                    tau_R12_Omega_phi(ii,7)=Omega;
                    tau_R12_Omega_phi(ii,8)=-1;
                    tau_R12_Omega_phi(ii,9)=mod(phi,2*pi);
                    ii=ii+1;
%
                    end
                end
            end
            end
        end
    end
end
%
save kei.dat tau_R12_Omega_phi -ascii;
%