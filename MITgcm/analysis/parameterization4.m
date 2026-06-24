clear; close all; clc;
set(0,'defaultAxesFontSize',14,'DefaultLineLineWidth',1.5);
set(groot,'defaultAxesXGrid','on','defaultAxesYGrid','on')

p_f=1.3e-4; p_N=1e-3; % rad/s
wavelen=1200; % topographic wavelength (meter)
k0=2*pi/wavelen; % topographic wavenumber (1/meter)

%% Data archive
U0=zeros(5,5); Ab=zeros(5,5);

% Topographic height
h0     =[  5     10     15     20     25   ]*2;

% a5
U0(1,:)=[0.1544 0.1550 0.1543 0.1538 0.1538]; 
Ab(1,:)=[45.5   46.4   45.5   43.1   43.1  ]+7;

% a10
U0(2,:)=[0.1525 0.1531 0.1513 0.1505 0.1513]; 
Ab(2,:)=[54.3   52.9   48.8   52.7   51.6  ];

% a15
U0(3,:)=[0.1497 0.1497 0.1465 0.1460 0.1449]; 
Ab(3,:)=[53.1   50.6   53.3   50.4   52.0  ];

% a20
U0(4,:)=[0.1462 0.1335 0.1290 0.1272 0.1215]; 
Ab(4,:)=[45.7   44.6   39.7   43.8   40.7  ];

% a25
U0(5,:)=[0.1290 0.1172 0.1091 0.1047 0.0966];
Ab(5,:)=[46.4   43.2   39.8   43.2   36.5  ];

Fr=p_N*h0'./U0; % topographic Froude number
Ds=1-(Ab/100); % dissipative fraction

%% Statistical Calculation
U0_mean=mean(U0, 2);
U0_std =std (U0, 0, 2);

Fr_mean=mean(Fr, 2);
Fr_std =std (Fr, 0, 2);

Ds_mean=mean(Ds, 2);
Ds_std =std (Ds, 0, 2);

%% Plot
if 1
    figure%('Position',[0 0 560 420])
    subplot(311)
    % scatter(h0,U0,'k'), hold on
    errorbar(h0,U0_mean,U0_std, 'ks--', 'MarkerFaceColor', 'k')
    xlabel('Topographic height $h_0$','interpreter','latex')
    ylabel('$|U_0^{eff}|$ (m/s)','interpreter','latex')
    title('Effective near-bottom speed')
    xlim([8 50]), ylim([0.09 0.17]), yticks(.08:.02:.18)
   
    subplot(312)
    % scatter(h0,Fr,'k'), hold on
    errorbar(h0,Fr_mean,Fr_std, 'ks--', 'MarkerFaceColor', 'k')
    xlabel('Topographic height $h_0$','interpreter','latex')
    ylabel('Fr$_t=Nh_0/|U_0^{eff}|$','Interpreter','latex')
    title('Topographic Froude number')
    xlim([8 50]), ylim([0 .6]), yticks(0:.2:.6)

    subplot(313)
    % scatter(h0,Ds,'k'), hold on
    errorbar(h0,Ds_mean,Ds_std, 'ks--', 'MarkerFaceColor', 'k')
    xlabel('Topographic height $h_0$','interpreter','latex')
    title('Dissipative fraction')
    xlim([8 50]), ylim([0.4 0.7]), yticks(0:.1:1)

    %% Global Adjustment
    hE = findobj(gcf, 'Type', 'errorbar');
    set(hE, ...
        'LineWidth', 1, ...   % Thicker vertical and horizontal strokes
        'CapSize', 10, ...      % Wider horizontal stroke
        'MarkerFaceColor', 'none'); % No fill for the square markers

    saveas(gcf,'vary_Fr.png')
end