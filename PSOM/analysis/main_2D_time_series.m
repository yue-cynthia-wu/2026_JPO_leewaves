clear, close all
addpath(genpath(pwd)), addpath('..')
set(0,'defaultAxesFontSize',16), set(0,'DefaultLineLineWidth',1.2);
p_dt=60; p_1D=30; 

Nstep_array=1440*6:30:1440*14;    % for 20 days
% Nstep_array=1440*7:60:1440*14; % looking for steady
it=Nstep_array/(p_1D*p_dt/60)+1;
t_day=it*p_1D*p_dt/(3600*24);

iz_array=256:-25:31; % -1800:200:0 m 
nz=length(iz_array);

%==========================================================================
%%                           2D time series
%==========================================================================
CDF2D=strcat('lee_yslice_088.cdf'); %ncdisp(CDF1);
ZC=ncread(CDF2D,'zc'); ZC=squeeze(ZC); zc=mean(ZC,1); % (m)
[Nx,~]=size(ZC);
u=ncread(CDF2D,'u'); v=ncread(CDF2D,'v'); w=ncread(CDF2D,'w');
u=squeeze(u(Nx/2,1,:,:)); v=squeeze(v(Nx/2,1,:,:)); w=squeeze(w(Nx/2,1,:,:)); 

% -------------------------------------------------------------------
figure('Renderer','painters', 'Position',[10 10 1200 800])
myAxes=tight_subplot(nz,3,[.02 .04],[.05 .05],[.05 .1]);
j=1;

for i=1:nz
    iz=iz_array(i);
    % ----------------------------------
    [~,~,tau]=my_fft(t_day,u(iz,it));
    u(iz,it)=u(iz,it)-mean(u(iz,it));

    axes(myAxes(1+3*i-3))
    plot(t_day,u(iz,it),'-'), grid on
    text(0.6,0.9,sprintf('τ=%.3f day',tau),...
         'FontSize',14,'Color','red','Units','Normalized')
    if i==1,  title('u'), end
    if i==nz, xlabel('time (day)'), end

    % ----------------------------------
    [~,~,tau]=my_fft(t_day,v(iz,it));    
    v(iz,it)=v(iz,it)-mean(v(iz,it));

    axes(myAxes(2+3*i-3))
    plot(t_day,v(iz,it),'-'), grid on
    text(0.6,0.9,sprintf('τ=%.3f day',tau),...
         'FontSize',14,'Color','red','Units','Normalized')
    if i==1,  title('v'), end
    if i==nz, xlabel('time (day)'), end

    % ----------------------------------
    [~,~,tau]=my_fft(t_day,w(iz,it));
    w(iz,it)=w(iz,it)-mean(w(iz,it));

    axes(myAxes(3+3*i-3))
    plot(t_day,w(iz,it),'-'), grid on
    text(0.6,0.9,sprintf('τ=%.3f day',tau),...
         'FontSize',14,'Color','red','Units','Normalized')
    if i==1,  title('w'), end
    if i==nz, xlabel('time (day)'), end

    % ----------------------------------
    % text(1.05,0.7,strcat('☆ #',num2str(j)),'Units','Normalized',...
    %      'FontSize',16,'FontWeight','bold','Color','red',...
    %      'EdgeColor','k');
    text(1.05,0.3,strcat('z=',num2str(round(zc(iz))),' m'),...
         'FontSize',16,'Color','#7E2F8E','Units','Normalized');    
    j=j+1;
end

set(myAxes,         'xlim',[t_day(1) t_day(end)])
set(myAxes(1:end-3),'xticklabel',[])    
set(myAxes(1:3:end),'ylim',[-1 1]*3e-3)
set(myAxes(2:3:end),'ylim',[-1 1]*3e-3)
set(myAxes(3:3:end),'ylim',[-1 1]*1e-3)

clear CDF2D ZC Nx it t_day iz_array iz nz
clear u v w zc i j tau myAxes

saveas(gcf,'1D_timeseries.eps','epsc')
