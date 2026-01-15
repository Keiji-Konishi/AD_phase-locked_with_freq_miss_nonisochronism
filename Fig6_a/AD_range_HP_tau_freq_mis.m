%
%===============================
% Stability of equilibrium point { Hopf bif points 
%===============================
clear all;
%%
% == Omega_bar, Delta ==
Omeg_bar=10; Delta=3.0;
% == K ==
K=1.5;
% == tau min, max ==
tau_min=0.0; tau_max=0.5;
%== number of tau ==
tau_number=10000;
%== ll max ==
ll_max=5;
%
ii_pp_mp=1;
ii_pm_mm=1;
%
%%
%== q ==
q=(K^4)-((1-K)^2)*(Delta^2);
%
%== l is varied ==
%
for l=0:ll_max
%
%
if q>0
    p_p=(Delta^2)/4-((1-K)^2)+sqrt(q);
    p_m=(Delta^2)/4-((1-K)^2)-sqrt(q);
    %-- p_p --
    if p_p > 0
        w_pp=Omeg_bar+sqrt(p_p);
        w_mp=Omeg_bar-sqrt(p_p);
        phi_m=acos((2*(1-K)^2-sqrt(q))/(K^2));
        if K < 1
            tau_pp=(phi_m/2+l*pi)/(Omeg_bar+sqrt(p_p));
            tau_mp=(-phi_m/2+l*pi)/(Omeg_bar-sqrt(p_p));
        else
            tau_pp=(pi-phi_m/2+l*pi)/(Omeg_bar+sqrt(p_p));
            tau_mp=(-pi+phi_m/2+l*pi)/(Omeg_bar-sqrt(p_p));
        end
        %
        tau_pp_mp(ii_pp_mp,1)=l;
        tau_pp_mp(ii_pp_mp,2)=0;  %-- amplitude --
        tau_pp_mp(ii_pp_mp,3)=tau_pp;
        tau_pp_mp(ii_pp_mp,4)=tau_mp;
        ii_pp_mp=ii_pp_mp+1;
    end
    %-- p_m --
    if p_m > 0
        w_pm=Omeg_bar+sqrt(p_m);
        w_mm=Omeg_bar-sqrt(p_m);
        phi_p=acos((2*(1-K)^2+sqrt(q))/(K^2));
        if K < 1
            tau_pm=(phi_p/2+l*pi)/(Omeg_bar+sqrt(p_m));
            tau_mm=(-phi_p/2+l*pi)/(Omeg_bar-sqrt(p_m));
        else
            tau_pm=(-phi_p/2+l*pi)/(Omeg_bar+sqrt(p_m));
            tau_mm=(phi_p/2+l*pi)/(Omeg_bar-sqrt(p_m));
        end
        %
        tau_pm_mm(ii_pm_mm,1)=l;
        tau_pm_mm(ii_pm_mm,2)=0;  %-- amplitude --
        tau_pm_mm(ii_pm_mm,3)=tau_pm;
        tau_pm_mm(ii_pm_mm,4)=tau_mm;
        ii_pm_mm=ii_pm_mm+1;
    end
end
end
%%
if ii_pp_mp >=2
    save tau_pp_mp.dat tau_pp_mp -ascii; 
end
if ii_pm_mm >= 2
    save tau_pm_mm.dat tau_pm_mm -ascii; 
end
%%
%
ii_L1=1;
ii_L2=1;
ii_L3=1;
ii_Linf=1;
%
Delta_1=-2+2*sqrt(2);
Delta_2=4;
Delta_3=2+2*sqrt(2);
%
K1=(-Delta+sqrt(Delta^2 + 4*Delta))/2;
K2=(+Delta-sqrt(Delta^2 - 4*Delta))/2;
K3=(+Delta+sqrt(Delta^2 - 4*Delta))/2;
K4=(1+(Delta^2)/4)/2;
%
p_p=(Delta^2)/4-((1-K)^2)+sqrt(q);
p_m=(Delta^2)/4-((1-K)^2)-sqrt(q);
phi_m=acos((2*(1-K)^2-sqrt(q))/(K^2));
phi_p=acos((2*(1-K)^2+sqrt(q))/(K^2));
%
%-- Sigma_1 --
if (K > K1) && (K < K4) && (K < 1) && (Delta > Delta_1)
    for tau=tau_min:(tau_max-tau_min)/tau_number:tau_max
        l_le_pp=floor(tau*(Omeg_bar+sqrt(p_p))/pi-phi_m/(2*pi))+1;  % l_{K<1}^{++}
        l_le_pm=floor(tau*(Omeg_bar+sqrt(p_m))/pi-phi_p/(2*pi))+1;  % l_{K<1}^{+-}
        l_le_mm=floor(tau*(Omeg_bar-sqrt(p_m))/pi+phi_p/(2*pi));  % l_{K<1}^{--}
        l_le_mp=floor(tau*(Omeg_bar-sqrt(p_p))/pi+phi_m/(2*pi));  % l_{K<1}^{--}
        if l_le_pm+l_le_mp == l_le_pp+l_le_mm+2
            tau_K_Delta_L1(ii_L1,1)=0; %-- amplitude --
            tau_K_Delta_L1(ii_L1,2)=tau; %-- stable tau --
            tau_K_Delta_L1(ii_L1,3)=-10; %-- enmpty tau--
            else
            tau_K_Delta_L1(ii_L1,1)=0; %-- amplitude --
            tau_K_Delta_L1(ii_L1,2)=-10; %-- enmpty tau--
            tau_K_Delta_L1(ii_L1,3)=tau; %-- unstable tau --
        end
        ii_L1=ii_L1+1;
    end
end
%
%-- Sigma_2 --
if (K > K4) && (K > 1)
    for tau=tau_min:(tau_max-tau_min)/tau_number:tau_max
        l_ge_mp=floor(tau*(Omeg_bar-sqrt(p_p))/pi+1-phi_m/(2*pi));  % l_{K>1}^{--}
        l_ge_pp=floor(tau*(Omeg_bar+sqrt(p_p))/pi-1+phi_m/(2*pi))+1;  % l_{K>1}^{++}
        if l_ge_mp == l_ge_pp+1
            tau_K_Delta_L2(ii_L2,1)=0; %-- amplitude --
            tau_K_Delta_L2(ii_L2,2)=tau; %-- stable tau --
            tau_K_Delta_L2(ii_L2,3)=-10; %-- enmpty tau--
            else
            tau_K_Delta_L2(ii_L2,1)=0; %-- amplitude --
            tau_K_Delta_L2(ii_L2,2)=-10; %-- enmpty tau--
            tau_K_Delta_L2(ii_L2,3)=tau; %-- unstable tau --
        end
        ii_L2=ii_L2+1;
    end
end
%
%-- Sigma_3 --
if  ((Delta < Delta_2) && (K > 1) && (K < K4)) ||... 
    ((Delta > Delta_2) && (K > 1) && (K < K2)) ||... 
    ((Delta > Delta_2) && (Delta < Delta_3) && (K > K3) && (K < K4)) 
    for tau=tau_min:(tau_max-tau_min)/tau_number:tau_max
        l_ge_pp=floor(tau*(Omeg_bar+sqrt(p_p))/pi-1+phi_m/(2*pi))+1;  % l_{K>1}^{++}
        l_ge_pm=floor(tau*(Omeg_bar+sqrt(p_m))/pi+phi_p/(2*pi));  % l_{K>1}^{+-}
        l_ge_mm=floor(tau*(Omeg_bar-sqrt(p_m))/pi-phi_p/(2*pi))+1;  % l_{K>1}^{--}
        l_ge_mp=floor(tau*(Omeg_bar-sqrt(p_p))/pi+1-phi_m/(2*pi));  % l_{K>1}^{--}
        if l_ge_pm+l_ge_mp == l_ge_pp+l_ge_mm
            tau_K_Delta_L3(ii_L3,1)=0; %-- amplitude --
            tau_K_Delta_L3(ii_L3,2)=tau; %-- stable tau --
            tau_K_Delta_L3(ii_L3,3)=-10; %-- enmpty tau--
            else
            tau_K_Delta_L3(ii_L3,1)=0; %-- amplitude --
            tau_K_Delta_L3(ii_L3,2)=-10; %-- enmpty tau--
            tau_K_Delta_L3(ii_L3,3)=tau; %-- unstable tau --
        end
        ii_L3=ii_L3+1;
    end
end
%
%
%-- Sigma_inf --
if  ((Delta > Delta_2) && (Delta < Delta_3) && (K > K2) && (K < K3)) ||...
    ((Delta > Delta_3) && (K > K2) && (K < K4))
%
    for tau=tau_min:(tau_max-tau_min)/tau_number:tau_max
        tau_K_Delta_Linf(ii_Linf,1)=0; %-- amplitude --
        tau_K_Delta_Linf(ii_Linf,2)=tau; %-- stable tau --
        tau_K_Delta_Linf(ii_Linf,3)=-10; %-- enmpty tau--
        ii_Linf=ii_Linf+1;    
    end
end
%
%
if ii_L1 > 1  
    save tau_L1.dat tau_K_Delta_L1 -ascii; 
end
if ii_L2 > 1
    save tau_L2.dat tau_K_Delta_L2 -ascii;
end
if ii_L3 > 1
    save tau_L3.dat tau_K_Delta_L3 -ascii;
end
if ii_Linf > 1
    save tau_Linf.dat tau_K_Delta_Linf -ascii; 
end
%