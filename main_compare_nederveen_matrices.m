clear all
close all
global eta gamma Pr rho c

%This script compares two implementations of Nederveen's transfer matrix for a cone with
%visco-thermal losses, for the conical frustum of Fig. 2 in Grothe, Baumgart,
%Nederveen (JASA 2023), closed at the far end:
% TM_con_nederveen.m  as published (Grothe, Baumgart, Nederveen, JASA 2023)
% TM_con_nederveen1.m revised (erratum in preparation): loss parameters with (1-j)
%                     throughout, normalized (AD-BC = 1)
%
%Figure 1: input impedance; Figure 2: reciprocity of TM_con_nederveen1.m
%Required functions: cons_ow.m, TM_con_nederveen.m, TM_con_nederveen1.m
%
%The input impedances computed with both transfer matrices agree to within machine precision.
%Timo Grothe, HfM Detmold, 11.12.2026


%% physical constants (air at 20 C)
[c, rho, ~, ~, eta, gamma, ~, ~, nu] = cons_ow(20);
Pr = nu^2;%[-]

%% geometry, closed far end, frequencies
r1 = 2.1e-3; r2 = 23.5e-3; L = 3;%[m]
Z2 = 1e32;%[Pa*s/m^3]
f = (40:1:300)';%[Hz]
xl = [0.8*min(f) max(f)];%[Hz] frequency axis limits

%% transfer matrices
[A0,B0,C0,D0] = TM_con_nederveen(r1,r2,L,f);
[A1,B1,C1,D1] = TM_con_nederveen1(r1,r2,L,f);

%% input impedances
Z0 = (A0.*Z2+B0)./(C0.*Z2+D0);
Z1 = (A1.*Z2+B1)./(C1.*Z2+D1);

%% reciprocity requires AD-BC = 1: error of TM_con_nederveen1
err1 = A1.*D1-B1.*C1-1;%[-] 

%% figure 1: input impedance
figure
subplot(3,1,1)
semilogy(f,abs(Z0),'.',f,abs(Z1),'o')
xlim(xl)
title('magnitude')
ylabel('|Z| [Pa*s/m^3]')
xlabel('f [Hz]')
legend('TM\_con\_nederveen','TM\_con\_nederveen1')
subplot(3,1,2)
plot(f,angle(Z0),'.',f,angle(Z1),'o')
xlim(xl)
title('phase')
ylabel('arg(Z) [rad]')
xlabel('f [Hz]')
subplot(3,1,3)
plot(f,real(Z1-Z0)./abs(Z0),'kx',f,imag(Z1-Z0)./abs(Z0),'k+')
xlim(xl)
title('deviation')
ylabel('(Z_{ned1}-Z_{ned})/|Z_{ned}| [-]')
xlabel('f [Hz]')
legend('real','imag')

%% figure 2: reciprocity of TM_con_nederveen1
figure
semilogy(f,abs(real(err1)),'kx',f,abs(imag(err1)),'k+')
xlim(xl)
ylim([1e-18 1e-12])
set(gca,'YTick',10.^(-18:-12))
ylabel('reciprocity error [-]')
xlabel('f [Hz]')
legend('|real(AD-BC)-1|','|imag(AD-BC)|')
title('TM\_con\_nederveen1')
