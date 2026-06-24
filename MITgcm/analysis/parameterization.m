clear, close all
set(0,'defaultAxesFontSize',16,'DefaultLineLineWidth',1);
set(groot,'defaultAxesXGrid','on','defaultAxesYGrid','on')

p_f=1.3e-4; p_N=1e-3; 
wavelen=1200; % topographic wavelength (meter)
k0=2*pi/wavelen; % topographic wavenumber (1/meter)

%% Theoretical fraction
grido=linspace(p_f,p_N,100);
F_diss=p_f./grido*100;
F_reab=100-F_diss;

%% Model fraction
% U0=     [.1800  .1509  .1254  .0998  .0742  .0482];
% F_reab0=[51      39.1  31.9   16.7   8      0    ];

U0=     [.1800  .1618  .1254  .0998  .0777  .0508];
F_reab0=[   51   37.7   31.9   16.7    1.1      0];


F_diss0=100-F_reab0;
o0=U0*k0;

%% Fitting
p=polyfit(o0(1:end-1)/p_f,F_diss0(1:end-1),1); % Polynomial coefficients
o0_fit=linspace(3*p_f,max(o0),100); % Range of o0 values
F_diss0_fit=polyval(p,o0_fit/p_f); % Evaluate the polynomial

%% Plot
figure('Renderer', 'painters', 'Position', [10 10 560/4*3 420/4*3])
plot(grido/p_f,F_diss,'k--','LineWidth',1), hold on
plot(0.18*k0/p_f,100-53,'pentagram','color','black','MarkerSize',11)
plot(o0/p_f,F_diss0,'diamond','color','black','MarkerSize',7)
plot(o0_fit/p_f,F_diss0_fit,'k','LineWidth',1)

x = [0.65 0.7];
y = [0.5  0.6];
annotation('textarrow',x,y,'String','$y = -0.1 \alpha + 1.2$',...
    'FontSize',16,'Interpreter','latex')

xlabel('$\alpha = |kU_0|/f$','Interpreter','latex')
xlim([1 7.5]), ylim([0 100])
title('Dissipative fraction')
legend('Kunze & Lien (2019)','Wu et al. (2023)','This paper','New parameterization',...
       'FontSize',12,'Location','southwest')

