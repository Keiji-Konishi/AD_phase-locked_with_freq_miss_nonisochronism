%
%===============================
% Stability region
%===============================
clear all;
%
%== parameter ==
Omeg_bar=10; Delta=3.0;
%== tau min, max, number ==
tau_min=0; tau_max=0.5;
tau_number=500; 
%== K min, max, number ==
K_min=0; K_max=5.0;
K_number=500; 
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
%== K is varied ==
for K=K_min:(K_max-K_min)/K_number:K_max
%
K1=(-Delta+sqrt(Delta^2 + 4*Delta))/2;
K2=(+Delta-sqrt(Delta^2 - 4*Delta))/2;
K3=(+Delta+sqrt(Delta^2 - 4*Delta))/2;
K4=(1+(Delta^2)/4)/2;
%
%
q=(K^4)-((1-K)^2)*(Delta^2);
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
                tau_K_Delta_L1(ii_L1,1)=Delta;
                tau_K_Delta_L1(ii_L1,2)=K;
                tau_K_Delta_L1(ii_L1,3)=tau;
                ii_L1=ii_L1+1;
            end
        end
    end
%
%-- Sigma_2 --
    if (K > K4) && (K > 1)
        for tau=tau_min:(tau_max-tau_min)/tau_number:tau_max
            l_ge_mp=floor(tau*(Omeg_bar-sqrt(p_p))/pi+1-phi_m/(2*pi));  % l_{K>1}^{--}
            l_ge_pp=floor(tau*(Omeg_bar+sqrt(p_p))/pi-1+phi_m/(2*pi))+1;  % l_{K>1}^{++}
            if l_ge_mp == l_ge_pp+1
                tau_K_Delta_L2(ii_L2,1)=Delta;
                tau_K_Delta_L2(ii_L2,2)=K;
                tau_K_Delta_L2(ii_L2,3)=tau;
                ii_L2=ii_L2+1;
            end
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
                tau_K_Delta_L3(ii_L3,1)=Delta;
                tau_K_Delta_L3(ii_L3,2)=K;
                tau_K_Delta_L3(ii_L3,3)=tau;
                ii_L3=ii_L3+1;
            end
        end
    end
%
%
%-- Sigma_inf --
    if  ((Delta > Delta_2) && (Delta < Delta_3) && (K > K2) && (K < K3)) ||...
        ((Delta > Delta_3) && (K > K2) && (K < K4))
%
        for tau=tau_min:(tau_max-tau_min)/tau_number:tau_max
        tau_K_Delta_Linf(ii_Linf,1)=Delta;
        tau_K_Delta_Linf(ii_Linf,2)=K;
        tau_K_Delta_Linf(ii_Linf,3)=tau;
        ii_Linf=ii_Linf+1;
        end
    end
%

    %
end
%
%
if ii_L1 > 1  
    save tau_K_Delta_L1.dat tau_K_Delta_L1 -ascii; 
end
if ii_L2 > 1
    save tau_K_Delta_L2.dat tau_K_Delta_L2 -ascii;
end
if ii_L3 > 1
    save tau_K_Delta_L3.dat tau_K_Delta_L3 -ascii;
end
if ii_Linf > 1
    save tau_K_Delta_Linf.dat tau_K_Delta_Linf -ascii; 
end
    %