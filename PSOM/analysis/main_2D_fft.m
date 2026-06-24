clear, close all
% addpath(genpath(pwd)), addpath('..')
set(0,'defaultAxesFontSize',16), set(0,'DefaultLineLineWidth',1.2);
iSavePlot=1; iConcat=0;
% iDir='zonal';      iP=[43,118,193]; % 1700,1100,500 m
% iDir='meridional'; iP=[43,118,193]; % 1700,1100,500 m
iDir='vertical';   iP=[1];
% iDir='vertical_1D'; iP=[1,5,9];

% Depth
% iZ=[168,175,181,187]; % 700, 650, 600, 550  m
% iZ=[143,150,156,162]; % 900, 850, 800, 750  m
% iZ=[68,93,118,131];   % 1500,1300,1100,1000 m

p_f=1.3e-4; p_N=1e-3; p_tau=2*pi/p_f/(3600*24); 
p_Lx=1200; k0=2*pi/p_Lx; U0=0.18;
m0=k0*sqrt((p_N^2-U0^2*k0^2)/(U0^2*k0^2-p_f^2));
p_Lz=2*pi/m0;
fprintf('k0 (at generation) = %.2e \n', k0)
fprintf('m0 (at generation) = %.2e \n', m0)
fprintf('Intrinsic freq at generation %.2fN \n', k0*U0/p_N)
fprintf('Multiply x-axis by factor of %.2f \n', k0/m0)
clear k0 m0 U0

p_dt=60; p_1D=30; p_day=[6 8];
iT=p_day(1)*3600*24/p_1D/p_dt:p_day(2)*3600*24/p_1D/p_dt-1; % index for 1D data
T_day=iT*p_1D*p_dt/(3600*24); % time vector

%% Read variables
if strcmp(iDir,'zonal')
    CDF='lee_yslice_088.cdf'; % along stream
    xc=ncread(CDF,'xc')*1e3;
    zc=ncread(CDF,'zc'); zc=squeeze(mean(squeeze(zc),1));
    if iConcat, x=[xc;xc+p_Lx;xc+p_Lx*2;xc+p_Lx*3]; else, x=xc; end %#ok<*UNRCH>
elseif strcmp(iDir,'meridional')
    CDF='lee_xslice_024.cdf'; % cross stream
    yc=ncread(CDF,'yc')*1e3; x=yc;
    zc=ncread(CDF,'zc'); zc=squeeze(mean(squeeze(zc),1));
else
    CDF='lee_yslice_088.cdf'; % vertical
    xc=ncread(CDF,'xc')*1e3; 
    zc=ncread(CDF,'zc'); zc=squeeze(mean(squeeze(zc),1)); x=zc;     
end

uh=ncread(CDF,'u')+1j*ncread(CDF,'v'); uh=squeeze(uh);
us=mean(uh(:,:,iT),3);  uh=uh-us; % remove time mean

%% ========================================================================
%% 2D data in terms of x/y/z and t
figure('Position',[10 10 900 250])
lp=length(iP);
myAxes=tight_subplot(1,3,[0 .02],[.25 .25],[.05 .1]);
%      tight_subplot(Nh,Nw,[gap_h gap_w],[lower upper],[left right])

for i=lp:-1:1
    ip=iP(i);
    if contains(iDir,'vertical')
        if contains(iDir,'1D')
            iT=(p_day(1)+p_day(2))/2*3600*24/p_1D/p_dt;
        end
        axes(myAxes(i));
        f=squeeze(uh(ip,:,iT));
    else
        axes(myAxes(lp-i+1));
        f=squeeze(uh(:,ip,iT));
    end
    % -----------------------------------------
    if contains(iDir,'1D')
        [Kx,F]=my_fft(x,f); % there is a factor of 2*pi
    else
        [Kx,Kt,F]=my_fft2(x,T_day,f); % there is a factor of 2*pi
        [F3,F4]=deal(zeros(size(F)/2));
        F1              =F(end/2+1:end   , end/2+1:end);
        F2              =F(1:end/2       , end/2+1:end);
        F3(2:end, 2:end)=F(end/2:-1:2    , end/2:-1:2 );
        F4(2:end, 2:end)=F(end:-1:end/2+2, end/2:-1:2 );
        F12=[F2+F4; F1+F3];
    end
    % -----------------------------------------
    if strcmp(iDir,'zonal')
        pcolor(Kx(:,end/2+1:end)*p_Lx,Kt(:,end/2+1:end)*p_tau,F12), shading interp
        xline([-1 1],'w--','LineWidth',1)
        set(gca,'xlim',[-5 5],'xtick',-5:5,'ylim',[0 5],'ytick',0:5,'TickDir','out')
        xlabel('$k/k_0$','Interpreter','latex'), clim([0 1]*5e-4) %clim([-7 -3])
        if i==lp, ylabel('$\omega_E/|f|$','Interpreter','latex'); else, set(gca,'yticklabel',[]), end
        title(strcat('depth = ',{' '}, num2str(round(-zc(ip)-5)),' m'),...
              'FontSize',14,'Color','k','Units','Normalized');
        if i==1, colorbar('Position',[0.92 0.25 0.02 0.5]), end

    elseif strcmp(iDir,'meridional')
        pcolor(Kx(:,end/2+1:end)*p_Lx,Kt(:,end/2+1:end)*p_tau,F12), shading interp
        xline([-1 1],'w--','LineWidth',1)
        set(gca,'xlim',[-5 5],'xtick',-5:5,'ylim',[0 5],'ytick',0:5,'TickDir','out')
        xlabel('$l/k_0$','Interpreter','latex'), clim([0 1]*1e-4)%, clim([-7 -3])
        if i==lp, ylabel('$\omega_E/|f|$','Interpreter','latex'); else, set(gca,'yticklabel',[]), end
        title(strcat('depth = ',{' '}, num2str(round(-zc(ip)-5)),' m'),...
              'FontSize',14,'Color','k','Units','Normalized');
        if i==1, colorbar('Position',[0.92 0.25 0.02 0.5]), end

    elseif strcmp(iDir,'vertical')
        pcolor(-Kx(:,end/2+1:end)*p_Lz,Kt(:,end/2+1:end)*p_tau,F12), shading interp
        set(gca,'xlim',[-125 125],'xtick',-100:50:100,'ylim',[0 5],'ytick',0:5,'TickDir','out')
        xlabel('$m/m_0$','Interpreter','latex'), clim([0 1]*1e-4)%, clim([-5 -3])
        if i==1, ylabel('$\omega_E/|f|$','Interpreter','latex'); else, set(gca,'yticklabel',[]), end
        title(strcat('x = ',{' '}, num2str(xc(ip)-50),' m'),...
              'FontSize',14,'Color','k','Units','Normalized');
        if i==1, colorbar('Position',[0.34 0.25 0.02 0.5]), end

    else
        plot(Kx*p_Lz,Kx.*F), set(gca,'XScale','log')
        xlabel('$m/m_0$','Interpreter','latex'), xlim([1 335]), ylim([0 2e-5])
        if i==1, ylabel('$m\mathcal{F}(u''_h)$','Interpreter','latex'); else, set(gca,'yticklabel',[]), end
        title(strcat('x =',{' '}, num2str(xc(ip)-50),' m'),...
              'FontSize',14,'Color','k','Units','Normalized');     
    end

    colormap("bone"); %cm=[jet(100);repmat([1 1 1],1,1)]; colormap(cm)
    % if i==1, colorbar('Position',[0.92 0.25 0.02 0.5]), end
    % if i==1, colorbar('Position',[0.34 0.25 0.02 0.5]), end
    xline(0,'w-','LineWidth',1.5), yline(1,'w--','LineWidth',1.5)
end

if strcmp(iDir,'zonal')
    sgtitle('Zonal and time Fourier transform','Fontsize',14,'Fontweight','bold')
    if iSavePlot, saveas(gcf,'fft2_xt.png'), end
elseif strcmp(iDir,'meridional')
    sgtitle('Meridional and time Fourier transform','Fontsize',14,'Fontweight','bold')
    if iSavePlot, saveas(gcf,'fft2_yt.png'), end
elseif strcmp(iDir,'vertical')
    sgtitle('Vertical and time Fourier transform','Fontsize',14,'Fontweight','bold')
    if iSavePlot, saveas(gcf,'fft2_zt.png'), end
else
    sgtitle('Variance-preserving vertical Fourier transform','Fontsize',14,'Fontweight','bold')    
    if iSavePlot, saveas(gcf,'fft_z.png'), end
end

%% ========================================================================
% %% 1D data in terms of x
% figure('Renderer','painters', 'Position',[10 10 600 1200])
% for i=1:lz
%     iz=iZ(i);
%     f=squeeze(u(:,iz,it)); 
%     if iConcat, f=[f;f;f;f]; end
%     
%     L=length(x);
%     Fs=1/(x(2)-x(1));
%     kx=Fs*(-(L/2):(L/2)-1)/L;
%     F=fft(f); F=fftshift(F);
% %     [kx,F]=my_fft(x,f);
% 
%     subplot(lz,2,2*(lz-i)+1)
%     plot(x/p_Lx,real(f),x/p_Lx,imag(f),'--'), grid on
%     if i==lz, title('Physical domain'), end
%     if i==1, xlabel('x/\lambda_0'), end
%     ylabel('u,v (m/s)')
%     
%     subplot(lz,2,2*(lz-i)+2)
% %     plot(kx*p_Lx,real(F),kx*p_Lx,imag(F),'--'), grid on
% %     plot(kx*p_Lx,real(F)), grid on
%     plot(kx*p_Lx,abs(F)), grid on
%     if i==lz, title('Fourier domain'), end
%     if i==1, xlabel('k/k_0'), end
%     ylabel('fft'), xticks(-6:6)
% 
%     text(0.6,0.5,strcat('z=',num2str(round(zc(iz))),' m'),...
%         'FontSize',16,'Color','#7E2F8E','Units','Normalized');
% end
% if iSavePlot, saveas(gcf,strcat('fft1_x_z1.eps'),'epsc'), end

%% ------------------------------ Timestamp -------------------------------
% timeDay=floor(it*p_dt*p_1D/3600/24); timeRes=it*p_dt*p_1D-timeDay*24*3600;
% timeHr =floor(timeRes/3600); timeRes=timeRes-timeHr*3600;
% timeMin=floor(timeRes/60);   timeSec=timeRes-timeMin*60;
% time=[timeDay timeHr timeMin timeSec];
% annotation('textbox',[.66 .96 .245 .03],...
%            'String',sprintf('@ Day %1d %02d:%02d:%02d',time),...
%            'Color','r','FontSize',16,'EdgeColor','k');

clear CDF iConcat iDir iSavePlot myAxes
clear iT T_day time timeDay timeHr timeMin timeSec timeRes
% clear x uh us i ip iP lp Kx Kt f F F1 F2 F3 F4 % within the loop
disp('Done!')