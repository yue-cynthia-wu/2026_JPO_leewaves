clear; close all; clc;
set(0,'defaultAxesFontSize',16,'DefaultLineLineWidth',1.5);
set(groot,'defaultAxesXGrid','on','defaultAxesYGrid','on')

p_f=1.3e-4; p_N=1e-3; 
wavelen=1200; % topographic wavelength (meter)
k0=2*pi/wavelen; % topographic wavenumber (1/meter)

%% Data archive
Ueff_ave=zeros(1,5); Ueff_err=zeros(1,5);
F_ab_ave=zeros(1,5); F_ab_err=zeros(1,5);

% Topographic amplitude
a   =[     5     10     15     20     25];

% a5
Ueff=[0.1544 0.1550 0.1543 0.1538 0.1538]; 
F_ab=[50.3   46.4   45.5   39.9   43.1  ];
Ueff_ave(1)=mean(Ueff); Ueff_err(1)= std(Ueff);
F_ab_ave(1)=mean(F_ab)+7; F_ab_err(1)= std(F_ab);

% a10
Ueff=[0.1525 0.1531 0.1513 0.1505 0.1513]; 
F_ab=[54.3   52.9   48.8   52.7   51.6  ];
Ueff_ave(2)=mean(Ueff); Ueff_err(2)= std(Ueff);
F_ab_ave(2)=mean(F_ab); F_ab_err(2)= std(F_ab);

% a15
Ueff=[0.1497 0.1497 0.1465 0.1460 0.1449]; 
F_ab=[53.1   50.6   53.3   50.4   52.0  ];
Ueff_ave(3)=mean(Ueff); Ueff_err(3)= std(Ueff);
F_ab_ave(3)=mean(F_ab); F_ab_err(3)= std(F_ab);

% a20
Ueff=[0.1462 0.1335 0.1290 0.1272 0.1215]; 
F_ab=[45.7   44.6   39.7   43.8   40.7  ];
Ueff_ave(4)=mean(Ueff); Ueff_err(4)= std(Ueff);
F_ab_ave(4)=mean(F_ab); F_ab_err(4)= std(F_ab);

% a25
Ueff=[0.1290 0.1172 0.1091 0.1047 0.0966];
F_ab=[46.4   43.2   39.8   43.2   36.5  ];
Ueff_ave(5)=mean(Ueff); Ueff_err(5)= std(Ueff);
F_ab_ave(5)=mean(F_ab); F_ab_err(5)= std(F_ab);

% Theoretical fraction
F_diss=p_f./(Ueff_ave*k0)*100;

clear Ueff F_ab

%% Plot
if 1
figure
    subplot(211)
    errorbar(2*a,Ueff_ave,Ueff_err,'-o','LineWidth',1.5,'CapSize',6, ...
        'MarkerSize',8); hold on;
    ylabel('|U_0^{eff}| (m/s)')
    title('Effective near-bottom speed |U_0^{eff}|')
    
    subplot(212)
    errorbar(2*a,100-F_ab_ave,F_ab_err,'-s','LineWidth',1.5,'CapSize',6, ...
        'MarkerSize',8); hold on;
    plot(2*a,F_diss,'--')
    xlabel('Topographic height h_0 (m)'), ylabel('(%)')
    legend('New parameterization','Kunze & Lien 2019','Location','SouthWest')

    title('Dissipative fraction')
    saveas(gcf,'vary_a1.png')
end

if 1
figure
    subplot(211)
    errorbar(2*a*p_N./Ueff_ave,Ueff_ave,Ueff_err,'-o','LineWidth',1.5,'CapSize',6, ...
        'MarkerSize',8); hold on;
    ylabel('|U_0^{eff}| (m/s)')
    title('Effective near-bottom speed |U_0^{eff}|')
    
    subplot(212)
    errorbar(2*a*p_N./Ueff_ave,100-F_ab_ave,F_ab_err,'-s','LineWidth',1.5,'CapSize',6, ...
        'MarkerSize',8); hold on;
    plot(2*a*p_N./Ueff_ave,F_diss,'--')
    xlabel('Topographic Froude number Fr_t'), ylabel('(%)')
    legend('New parameterization','Kunze & Lien 2019','Location','SouthWest')
    
    title('Dissipative fraction')
    saveas(gcf,'vary_a2.png')
end