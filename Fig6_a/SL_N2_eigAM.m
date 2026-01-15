% SCRIPT "myDDE_test1.m" relevant to Test 1 in [1, Chapter 8]
%
% This script defines functions and parameters of the system of d linear
% Delay Differential Equations (DDEs)
%
% x'(t)=Atilde(t)x(t)
%   +sum_{u=1}^{q}Btilde_{u}(t)*x(t-d_{u})
%   +sum_{v=1}^{w}int_{-l_{v}}^{-r_{v}}Ctilde_{v}(t,theta)x(t+theta)dtheta
%
% according to the notation in [1, Chapter 7].
%
% The script can be used in
% -"eigAM.m" to approximate the eigenvalues of the infinitesimal generator
%  in the AUTONOMOUS case based on the method described in [1, Chapter 5]
%  and originally in [3].
% -"eigTMN.m" to approximate the eigenvalues of the evolution operator in
%  the NONAUTONOMOUS case based on the method described in
%  [1, Chapter 6] and originally in [2].
%
% Version 1.0, june 5, 2014.
%
% References:
%  [1] D. Breda, S. Maset and R. Vermiglio, "Stability of linear delay
%      differential equations - A numerical approach with MATLAB", in
%      Control, Automation and Robotics, T. Basar, A. Bicchi and M. Krstic
%      eds., Springer, New York, 2015, ISBN 978-1-4939-2106-5.
%  [2] D. Breda, S. Maset and R. Vermiglio, "Approximation of eigenvalues
%      of evolution operators for linear retarded functional differential
%      equations", SIAM J. Numer. Anal. 50(3):1456-1483, 2012.
%  [3] D. Breda, S. Maset and R. Vermiglio, "Pseudospectral differencing
%      methods for characteristic roots of delay differential equations",
%      SIAM J. Sci. Comput. 27(2):482-495, 2005.

%% MEMO LIST OF POSSIBLE PARAMETERS
b=par(1);
K=par(2);
tau=par(3);
Omega=par(4);
phi=par(5);
R1=par(6);
R2=par(7);

%% DIMENSION OF THE DDE
d=4;

%% CURRENT TIME TERM
%
phi_p=phi+Omega*tau;
phi_m=phi-Omega*tau;
%
AA1=[   1-K-3*(R1^2)                        +K*R2*sin(phi_m);
        -2*b*R1-K*(R2/(R1^2))*sin(phi_m)    -K*(R2/R1)*cos(phi_m)];
%
AA2=[   1-K-3*(R2^2)                        -K*R1*sin(phi_p);
        -2*b*R2+K*(R1/(R2^2))*sin(phi_p)    -K*(R1/R2)*cos(phi_p)];
%
BB1=[   +K*cos(phi_m)                   -K*R2*sin(phi_m);
        +(K/R1)*sin(phi_m)              +K*(R2/R1)*cos(phi_m)];

BB2=[   +K*cos(phi_p)                   +K*R1*sin(phi_p);
        -(K/R2)*sin(phi_p)              +K*(R1/R2)*cos(phi_p)];
%
Atilde=@(t,d,par) [ AA1          zeros(2); 
                    zeros(2)     AA2      ];
%
%% DISCRETE DELAY TERMS
dd=[tau];

Btilde{1}=@(t,d,par) [  zeros(2)  BB1       ;
                        BB2       zeros(2)  ]; %INPUT: dxd matrix or call to Btilde1.m

%% DISTRIBUTED DELAY TERMS
l=[];
r=[];
Ctilde{1}=@(t,theta,d,par) [];
