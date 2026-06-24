clear, close all
set(0,'defaultAxesFontSize',14,'DefaultLineLineWidth',1.5);
set(groot,'defaultAxesXGrid','on','defaultAxesYGrid','on')

p_f=1.3e-4; p_N=1e-3; 
p_lambda=1200; % topographic wavelength (meter)
p_k=2*pi/p_lambda; % topographic wavenumber (1/meter)
myMarkerSize=10;

%% Model fraction
a=linspace(7.2,2,6);
A1=[51.3  40  32  18  8.7 00.0]/100; % Kz = 1e-4
% A2=[53.2  39  30  20  11  00.0]/100; % Kz = 1e-3
y1=1-A1;
% y2=1-A2;

%% Fitting
a_fit=linspace(1,p_N/p_f,100); % Range of o0 values
myfit=polyfit(a,y1,1);  
y_fit=polyval(myfit,a_fit); % Evaluate the polynomial

%% Plot
figure('Position',[0 0 800 420])
plot(a_fit,y_fit,'k','LineWidth',1.2), hold on
plot(a_fit,1./a_fit,'k--','LineWidth',1.2)
plot(0.18*p_k/p_f,1-.53,'o','MarkerSize',myMarkerSize-2,'color','r')
plot(a,y1,'+','MarkerSize',myMarkerSize,'color','b')
% plot(a,y2,'x','MarkerSize',myMarkerSize,'color',[0, 0.5, 0])
errorbar(0.175*p_k/p_f,.48,.04, 's','color',[0.12, 0.53, 0.22],'LineWidth',1.5,'MarkerSize',myMarkerSize);


mystring=sprintf('$y = %.1f \\alpha %+.1f$', myfit(1),myfit(2));
annotation('textarrow',[0.6 0.55],[0.78 0.73],'String',mystring,...
    'FontSize',16,'Interpreter','latex')

mystring=sprintf('$y = 1/\\alpha$');
annotation('textarrow',[0.65 0.6],[0.35 0.3],'String',mystring,...
    'FontSize',16,'Interpreter','latex')

xlabel('$\alpha = |k_0U_0/f|$','Interpreter','latex')
% ylabel('$y= \frac{\int \varepsilon dz}{\overline{\tilde w\tilde p}}$','Interpreter','latex')
xlim([1 p_N/p_f]), ylim([0 1])
title('Dissipative fraction')
legend('New parameterization','Kunze & Lien (2019)','Wu et al. (2023): K_z = 3\times10^{-4} m^2/s',...
       'PSOM: K_z = 10^{-4} m^2/s',...%'PSOM: Kz = 4 \times 10^{-3} m^2/s',...
       'MITgcm: KLP parameterization',...
       'FontSize',12,'Location','eastoutside')
saveas(gcf,'paramterization.png')

clear p_f p_N p_lambda p_k U A1 A2
clear a0 a a_fit y0 y1 y2 y_fit x x_fit mystring
