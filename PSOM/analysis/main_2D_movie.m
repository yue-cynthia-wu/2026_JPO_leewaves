clear, close all
addpath(genpath(pwd)), addpath('..')
set(0,'defaultAxesFontSize',18), set(0,'DefaultLineLineWidth',1.2);
p_g=9.81; p_R0=1027; p_Nf=15;
iDir='across'; iPlot=0;
% iDir='along';

%% Choose variables
% varName='vs'; %cl=[-1 1]*5e-5;
varName='EFw'; %cl=[-1 1]*5e-5;
cm='fill_bluewhitered'; ct=NaN; 
% cm='fill_bluewhitered_contour'; ct=0:1;

p_dt=60*30; % timestep*output2D_interval (second)
it_window  =round(24*3600/p_dt *0.5714*2);
it_steady=1+( 2*(3600*24/p_dt) : 1 : 8*(3600*24/p_dt) ); % Day 6~8
it_plot  =it_steady(1+it_window:end-it_window); 

% t_day=(1:Nt)*p_dt/3600/24;
% u =ncread(CDF,'u');
% v =ncread(CDF,'v');
% w =ncread(CDF,'w');
% E=.5*(u.^2+v.^2+w.^2);
% E0=squeeze(mean(mean(mean(E,1),2),3));

%% Read z-coordinate
CDF3D=strcat('lee_full_',sprintf('%05d',0),'.cdf'); 
ZF=ncread(CDF3D,'zf'); ZD=squeeze(ZF(2:end-1,2:end-1,2));
if strcmp(iDir,'along')
    CDF2D='lee_yslice_088.cdf'; % along stream
    xc=ncread(CDF2D,'xc');
    zf=squeeze(ZF(2:end-1,88,:)); zd=squeeze(ZD(:,88));
else
    % CDF2D='lee_xslice_006.cdf'; % cross stream
    CDF2D='lee_xslice_024_wp.cdf'; % cross stream
    xc=ncread(CDF2D,'yc');
    zf=squeeze(ZF(6,2:end-1,:)); zd=squeeze(ZD(24,:))';
end
dz=diff(zf(:,2:end),1,2); dy=xc(2)-xc(1);
day=ncread(CDF2D,'day'); Nt=length(day);
ZC=ncread(CDF2D,'zc'); ZC=squeeze(ZC); zc=mean(ZC,1); % (m)
[Nx,Nz]=size(ZC);
clear ZF ZD zf day

%% Choose variable to plot
if strcmp(varName(1),'u')
    u =ncread(CDF2D,'u'); u=squeeze(u);
    if strcmp(varName,'u')
        var=u; cl=[0 1]*0.18; 
    else
        u_s=mean(u(:,:,it_steady),3);
        if strcmp(varName,'us')
            var=u_s; 
        else
            var=u-u_s; cl=[-1 1]*1e-2;
        end
    end
% ------------------------------------
elseif strcmp(varName(1),'v')
    v=ncread(CDF2D,'v'); v=squeeze(v);
    if strcmp(varName,'v')
        var=v; cl=[-1 1]*1e-2;
    else
        v_s=mean(v(:,:,it_steady),3); 
        if strcmp(varName,'vs')
            var=v_s;
        else
            var=v-v_s; cl=[-1 1]*1e-2;
        end
    end
% ------------------------------------    
elseif strcmp(varName(1),'w')
    w =ncread(CDF2D,'w'); w=squeeze(w);
    if strcmp(varName,'w')
        var=w; cl=[-1 1]*5e-3;
    else
        w_s=mean(w(:,:,it_steady),3);
        if strcmp(varName,'ws')
            var=w_s; 
        else
            var=w-w_s; cl=[-1 1]*1e-3;
        end
    end
% ------------------------------------    
elseif strcmp(varName(1),'r')
    r=ncread(CDF2D,'rho')-p_R0; r=squeeze(r);
    if strcmp(varName,'r')
        % var=r; cm='fill_contour_tempo'; cl=[0 .2];
        error('No useful information...')
    else
        r_s=mean(r(:,:,it_steady),3); 
        if strcmp(varName,'rs')
            var=r_s; cm='fill_contour_tempo';
        else
            var=r-r_s; cl=[-1 1]*1e-3;
        end
    end
% ------------------------------------        
elseif strcmp(varName(1:2),'EF') % Energy Flux
    disp('Energy Flux')
    if strcmp(varName,'EF')      
        disp('total')
        vp_bar=squeeze(ncread(CDF2D,'term_vp_bar'));
        wp_bar=squeeze(ncread(CDF2D,'term_wp_bar'));
        vp_pri=squeeze(ncread(CDF2D,'term_vp_pri'));
        wp_pri=squeeze(ncread(CDF2D,'term_wp_pri'));   
        vp=vp_bar+vp_pri; wp=wp_bar+wp_pri;
        cl=[-1 1]*1e-6;
        clear vp_bar wp_bar vp_pri wp_pri
    elseif strcmp(varName(1:3),'EFm')
        disp('on mean flow')
        vp=squeeze(ncread(CDF2D,'term_vp_bar'));
        wp=squeeze(ncread(CDF2D,'term_wp_bar'));
        cl=[-1 1]*1e-6;
    elseif strcmp(varName(1:3),'EFw')
        disp('on waves')
        vp=squeeze(ncread(CDF2D,'term_vp_pri'));
        wp=squeeze(ncread(CDF2D,'term_wp_pri'));    
        cl=[-1 1]*1e-9;
    end
    
    [divY,divZ]=deal(zeros(Nx,Nz,Nt));
    for it=1:Nt    
    for ix=1:Nx
        for iz=Nz-1:-1:1
            divZ(ix,iz,it)=(wp(ix,iz+1,it)-wp(ix,iz,it))./dz(ix,iz)/p_R0; 
        end
    end
    end
    
    for it=1:Nt    
    for iz=1:Nz
        for ix=Nx-1:-1:1
            divY(ix,iz,it)=(vp(ix+1,iz,it)-vp(ix,iz,it))./dy/p_R0; 
        end
    end
    end
    var  =-divY-divZ;
    varName = 'divZ';
    
    var_s=mean(var(:,:,it_steady),3);
    var  =var-var_s; % remove time average
    var  =movmean(var,it_window,3);  % time average over it_window
    % var=var_s; % time average over it_steady
    % -------------------------------------------    
    var_z=mean(var(:,1+p_Nf:end),1);  
    
%     figure('Renderer', 'painters', 'Position', [10 10 400 600])    
%     plot(var_z ,zc(1,1+p_Nf:end),'k','LineWidth',2), hold on, grid on
%     plot(varm_z,zc(1,1+p_Nf:end),'-')
%     plot(varw_z,zc(1,1+p_Nf:end),'--')
%     plot(varm_z+varw_z,zc(1,1+p_Nf:end),'g.','MarkerSize',6)
%     title('Pressure work'), legend('total','mean','wave','mean+wave')
%     ylim([zc(1+p_Nf) 0]), yticks(-2000:200:0)
    
    % -------------------------------------------
    if iPlot
        divY_z=mean(squeeze(divY(:,:,mean(it_steady))),1);
        divZ_z=mean(squeeze(divZ(:,:,mean(it_steady))),1);
        if strcmp(varName,'EFm')
            figure('Renderer','painters', 'Position',[10 10 200 600])
            plot(-divY_z,zc,'--',-divZ_z,zc)    
            xlim([-2 4]*1e-10), xticks([-2 0 2 4]*1e-10), grid on
            title({'Pressure work','on mean flow'})
            saveas(gcf,'2D_term_EFm_z.eps','epsc')
        else
            figure('Renderer','painters', 'Position',[10 10 200 600])
            plot(-divY_z,zc,'--',-divZ_z,zc)    
            xlim([-2 4]*1e-10), xticks([-2 0 2 4]*1e-10), grid on
            title({'Pressure work','on waves'})     
            saveas(gcf,'2D_term_EFw_z.eps','epsc')
        end
    end
% -------------------------------------------------------------------------
%     % Find hydrostatic pressure
%     r=ncread(CDF2D,'rho'); r=squeeze(r);  
%     p=zeros(size(r));
%     for it=1:Nt
%     for ix=1:Nx
%         for iz=Nz-1:-1:1
%             p(ix,iz,it)=p(ix,iz+1,it)+r(ix,iz,it)*dz(ix,iz)*p_g;
%         end
%     end
%     end
%     p_s=mean(p(:,:,it_steady),3); p=p-p_s; % perturbation
% %     p=mean(p(:,:,it_steady),3); % perturbation
%     
%     % Wave pressure work
%     % u=ncread(CDF2D,'v')/1e3; u=squeeze(u); ufpf=u.*p; 
%     w=ncread(CDF2D,'w')/1e3; w=squeeze(w); 
% %     w_s=mean(w(:,:,it_steady),3); w=w-w_s; % perturbation
%     w=mean(w(:,:,it_steady),3); % perturbation
%     wfpf=mean(w.*p,1); wfpf=repmat(wfpf,Nx,1); % over wavelength
%     
%     [Nx,Nz,Nt]=size(wfpf);
%     divZ=zeros(Nx,Nz,Nt); %[divX,divZ]=deal(zeros(Nx,Nz,Nt));
%     for it=1:Nt
%     for ix=1:Nx
%         for iz=Nz-1:-1:1
%         divZ(ix,iz,it)=(wfpf(ix,iz+1,it)-wfpf(ix,iz,it))./dz(ix,iz); 
%         end
%     end
%     end
%     
%     var=divZ;
% %     var_s=mean(var(:,:,it_steady),3); var=var-var_s; % remove lee
% %     var=mean(var(:,:,it_steady),3); 
%     var=movmean(var,28,3); 
% %     cl=[-1 1]*50;
% -------------------------------------------------------------------------
end

clear r p dy dz w vp wp divY divZ it ix iz

%% Make video
if ~iPlot
    if ndims(var)<3, it_plot=1; end %#ok<*ISMAT> % for steady signals

    if exist('cl','var')
        plot_2D(xc/1e3,ZC,var,varName,p_dt,it_plot,iDir,p_Nf,zd,cm,ct,cl)
    else
        plot_2D(xc/1e3,ZC,var,varName,p_dt,it_plot,iDir,p_Nf,zd,cm,ct)
    end
end
clear CDF2D CDF3D day ct cm cl iDir % var varname
disp('Done!')