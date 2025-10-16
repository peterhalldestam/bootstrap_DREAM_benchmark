clear all
close all
clc

% Setting new density profile
ne0 = 2e19;
nea = 5e18;
Te0 = 3;
Tea = 0.5;
pe0 = Te0*ne0;
pea = Tea*nea;

rho_plot = linspace(0,1,101);

ap = 10;
bp = 10;
at = 10;
bt = 10;

pe  = (pe0-pea).*(1-rho_plot.^bp).^ap + pea;
Te  = (Te0-Tea).*(1-rho_plot.^bt).^at + Tea;
ne  = pe./Te;

dlnpdrho_e = -ap*bp*rho_plot.^(bp-1).*(pe0-pea).*(1-rho_plot.^bp).^(ap-1)./pe;
dlnTdrho_e = -at*bt*rho_plot.^(bt-1).*(Te0-Tea).*(1-rho_plot.^bt).^(at-1)./Te;
dlnndrho_e = dlnpdrho_e - dlnTdrho_e;

pi = pe;
Ti = Te;
ni = ne;
Zi = 1;

dlnpdrho_i = dlnpdrho_e;
dlnTdrho_i = dlnTdrho_e;
dlnndrho_i = dlnndrho_e;

figure('Name','gradients')
plot(rho_plot,dlnTdrho_e,rho_plot,dlnndrho_e,rho_plot,dlnpdrho_e)
xlabel('Normalised poloidal flux $\psi_n$ [-]')
ylabel('Gradients')
legend('lnT','lnn','lnp')

ap = 0.25;
Rp = 0.80;
eps      = rho_plot*ap/Rp;
pnhu_e_s = 0;
ft       = eps.^0.5;
x        = ft./(1-ft);
x_s      = 1 - (1 - eps).^2./sqrt(1-eps.^2)./(1 + 1.46*sqrt(eps));
X        = ft./(1 + (1-0.1*ft).*sqrt(pnhu_e_s) + 0.5*(1-ft).*pnhu_e_s/Zi);
D        = 1.414*Zi + Zi^2 + x*(0.754 + 2.657*Zi + 2*Zi^2) + x.^2*(0.348 + 1.243*Zi + Zi^2);
alpha    = -1.172./(1 + 0.462*Zi);

L31    = x.*(0.754 + 2.21*Zi + Zi^2 + x*(0.348 + 1.243*Zi + Zi^2))./D;
L31_s = (1 + 1.4/(Zi+1))*X - 1.9/(Zi+1)*X.^2 + 0.3/(Zi+1)*X.^3 + 0.2/(Zi+1)*X.^4;
L32    = -x*(0.884 + 2.074*Zi)./D;
L32_s   = -(0.51 + 1.31*Zi)/Zi/(1 + 0.44*Zi)*(x_s - x_s.^4)...
    +(5.95 + 3.57*Zi)/(1 + 2.70*Zi + 0.546*Zi^2)*(x_s.^2 - x_s.^4)...
    -(3.92 + 3.57*Zi)/(1 + 2.70*Zi + 0.546*Zi^2)*(x_s.^3 - x_s.^4);
L34    = L31;
L34_s  = L31_s;

A1_i   = Ti./(Zi*Te).*dlnpdrho_i;
A1     = dlnpdrho_e + A1_i;
A2     = dlnTdrho_e;
A4     = alpha.*Ti./(Zi*Te).*dlnTdrho_i;

qe = 1.602176462e-19;%Absolute value of the electron charge (C)
const  = qe*10^3*10^(-6); %from keV to J and from A to MA

% Hirshman
curr_fsav_hir = - pe./(rho_plot*ap+Rp).^2.*(L31.*A1 + L32.*A2 + L34.*A4)*const;

% Hinton & Hazeltine
curr_fsav_hin_e = -pe./(rho_plot*ap+Rp).^2.*(0.69*dlnTdrho_e + 2.44*dlnndrho_e)*const;
curr_fsav_hin_i = -pe./(rho_plot*ap+Rp).^2.*(L31.*A1_i + L34.*A4)*const;
curr_fsav_hin   = curr_fsav_hin_e + curr_fsav_hin_i;

% Sauter
curr_fsav_sau = - pe./(rho_plot*ap+Rp).^2.*(L31_s.*A1 + L32_s.*A2 + L34_s.*A4)*const;


figure('Name',strcat('Bootstrap current'))
subplot(1,2,1)
plot(rho_plot,Te/Te(1),rho_plot,ne/ne(1),rho_plot,pe/ne(1)/Te(1))
xlabel('Normalised poloidal flux $\psi_n$ [-]')
ylabel('Normalised values')
legend('T','n','p','Location','best')
grid minor

subplot(1,2,2)
plot(rho_plot,curr_fsav_hin,rho_plot,curr_fsav_sau,rho_plot,curr_fsav_hir)
legend('Hinton','Sauter','Hirshman','Location','best')
xlabel('Normalised poloidal flux $\psi_n$ [-]')
ylabel('Plasma current density [MA/m$^{2}$]')
grid minor