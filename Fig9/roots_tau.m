clear
close all
%
tau_min=0.05; %delay min
tau_max=0.40; %delay maxn
%
tau_space = linspace(tau_min,tau_max,3500+1); %tau space
%
K = 1.5; %coupling_strength
Delta = 3.0;% freq diff
Omega_bar = 10;% average freq
M = 20;%the discretization index (larger M=> smaller error
%
Omega1 = Omega_bar + Delta/2; % OSC1
Omega2 = Omega_bar - Delta/2; % OSC2
%
for tau_i = 1:length(tau_space)
    tau=tau_space(tau_i);
    par = [Omega1,Omega2,K,tau];
    [lambda,MM] = eigAM('Two_SL',par,M);
    [Rral_max,In]=max(real(lambda));
    lam(tau_i,1)=tau;
    lam(tau_i,2)=real(lambda(In));
    lam(tau_i,3)=imag(lambda(In));
    lam(tau_i,4)=real(lambda(In+2));
    lam(tau_i,5)=imag(lambda(In+2));
    lam(tau_i,6)=real(lambda(In+4));
    lam(tau_i,7)=imag(lambda(In+4));
end
%
q=(K^4)-((1-K)^2)*(Delta^2);
pp=(Delta^2)/4-((1-K)^2)+sqrt(q);
pm=(Delta^2)/4-((1-K)^2)-sqrt(q);
wpp=Omega_bar+sqrt(pp);
wpm=Omega_bar+sqrt(pm);
wmm=Omega_bar-sqrt(pm);
wmp=Omega_bar-sqrt(pp);
ww=[0 wpp 0 wpm 0 wmm 0 wmp];
%
%plot(lam(:,2),lam(:,3),'x',lam(:,4),lam(:,5),'x',lam(:,6),lam(:,7),'x')
%plot(lam(:,2),lam(:,3),'x',lam(:,4),lam(:,5),'x')
%plot(lam(:,2),lam(:,3),'x')

save lam_tau_Omega10_K15_Delta30.dat lam -ascii
save ww_pp_pm_mm_mp_Omega10_K15_Delta30.dat ww -ascii
