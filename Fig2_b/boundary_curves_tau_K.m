%
%===============================
% Boundary curves
%===============================
clear all;
%
%== parameters ==
Omeg_bar=10;
Delta=3.0;
%== delay min, max ==
tau_min=0; tau_max=0.5;
%== coupling strength min, max ==
K_min=0; K_max=5.0;
%== number of K ==
K_number=20000;
%
ii_pp_mp=1;
ii_pm_mm=1;
%
%== l is varied ==
%
for l=0:5
%    
%== K is varied ==
%
for K=K_min:(K_max-K_min)/K_number:K_max
%
    %== q ==
    q=(K^4)-((1-K)^2)*(Delta^2);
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
            tau_K_pp_mp(ii_pp_mp,1)=l;
            tau_K_pp_mp(ii_pp_mp,2)=K;
            tau_K_pp_mp(ii_pp_mp,3)=tau_pp;
            tau_K_pp_mp(ii_pp_mp,4)=tau_mp;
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
            tau_K_pm_mm(ii_pm_mm,1)=l;
            tau_K_pm_mm(ii_pm_mm,2)=K;
            tau_K_pm_mm(ii_pm_mm,3)=tau_pm;
            tau_K_pm_mm(ii_pm_mm,4)=tau_mm;
            ii_pm_mm=ii_pm_mm+1;
        end
    end
    %
end
    %
end
%
if ii_pp_mp >=2
    save tau_K_pp_mp.dat tau_K_pp_mp -ascii; 
end
if ii_pm_mm >= 2
    save tau_K_pm_mm.dat tau_K_pm_mm -ascii; 
end
    %