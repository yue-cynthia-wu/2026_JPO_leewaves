clear; close all; clc;
set(0,'defaultAxesFontSize',14,'DefaultLineLineWidth',1.5);
set(groot,'defaultAxesXGrid','on','defaultAxesYGrid','on')

p_f=1.3e-4; p_N=1e-3; 
wavelen=1200; % topographic wavelength (meter)
k0=2*pi/wavelen; % topographic wavenumber (1/meter)

%% Data archive
Ueff=zeros(5,5);
F_ab=zeros(5,5);

% Topographic amplitude
a   =[     5     10     15     20     25];

% a5
Ueff(1,:)=[0.1544 0.1550 0.1543 0.1538 0.1538]; 
Fr_t(1,:) =2*a(1)*p_N./Ueff(1,:);
F_ab(1,:)=[50.3   46.4   45.5   39.9   43.1  ]+7;

% a10
Ueff(2,:)=[0.1525 0.1531 0.1513 0.1505 0.1513]; 
Fr_t(2,:)=2*a(2)*p_N./Ueff(2,:);
F_ab(2,:)=[54.3   52.9   48.8   52.7   51.6  ];

% a15
Ueff(3,:)=[0.1497 0.1497 0.1465 0.1460 0.1449]; 
Fr_t(3,:)=2*a(3)*p_N./Ueff(3,:);
F_ab(3,:)=[53.1   50.6   53.3   50.4   52.0  ];

% a20
Ueff(4,:)=[0.1462 0.1335 0.1290 0.1272 0.1215]; 
Fr_t(4,:)=2*a(4)*p_N./Ueff(4,:);
F_ab(4,:)=[45.7   44.6   39.7   43.8   40.7  ];

% a25
Ueff(5,:)=[0.1290 0.1172 0.1091 0.1047 0.0966];
Fr_t(5,:)=2*a(5)*p_N./Ueff(5,:);
F_ab(5,:)=[46.4   43.2   39.8   43.2   36.5  ];

%% Plot
if 1
    Fr=0.05:0.01:0.52;
    figure%('Position',[0 0 560 420])
    subplot(211)
    scatter(Fr_t,Ueff,'k'), hold on
    myfit=polyfit(Fr_t,Ueff,1);
    plot(Fr, Fr*myfit(1)+myfit(2), 'k--', 'LineWidth',1);

    xlabel('Topographic Froude number Fr_t')
    ylabel('$|U_0^{eff}|$ (m/s)','interpreter','latex')
    title('Effective near-bottom speed |U_0^{eff}|')
    ylim([0.0 0.2])
   
    subplot(212)
    scatter(Fr_t,1-F_ab/100,'k'), hold on
    myfit=polyfit(Fr_t,1-F_ab/100,1);
    plot(Fr, Fr*myfit(1)+myfit(2), 'k--', 'LineWidth',1);

    xlabel('Topographic Froude number Fr_t')
    % ylabel('$\varepsilon/\langle w''p''\rangle$','interpreter','latex')
    % ylabel('Dissipation/Generation')
    title('Dissipative fraction')
    ylim([0 1])

    saveas(gcf,'vary_Fr.png')
end