clear, %close all
p_g=9.81; p_R0=1027; p_f=1.3e-4;    p_n=1e-3;
p_Nf=0;  p_dt=60;   p_k=2*pi/1200; p_rest=1/(86400); 
iBiharmonic=1; p_nux=125; p_nuy=125; p_nuz=1e-4;

my_ylim=[-1889 0];  my_ytick=-2000:200:0; my_ytick_label=2000:-200:0;
load('3D_data_frame.mat')
load('3D_data_terms.mat')
load('3D_data_steady.mat','us','vs','ws','bs')

%% ========================================================================
% Slice of steady variables
if 0
    CDF1=strcat('lee_full_',sprintf('%05d',1440*6),'.cdf');
    u  =ncread(CDF1,'u');   u  =  u(2:end-1,2:end-1,2+p_Nf:end-1); up=u-us; 
%     v  =ncread(CDF1,'v');   v  =  v(2:end-1,2:end-1,2+p_Nf:end-1); vp=v-vs;
%     w  =ncread(CDF1,'w');   w  =  w(2:end-1,2:end-1,2+p_Nf:end-1); wp=w-ws;
%     rho=ncread(CDF1,'rho'); rho=rho(2:end-1,2:end-1,2+p_Nf:end-1); bp=b-bs;
%     b  =-p_g*(rho-rho_star)/p_R0; 
    % -------------------------------------------
    islice=[Nx/2,Ny/2]; cm='fill_bluewhitered'; cl=NaN; ct=0; cbar_ticks=NaN; iFormat='EPS';
%     var=U;  varName='$\bar{u}$';   varUnit='m s^{-1}'; cm='fill_bluewhitered_contour';  ct=0.01:0.02:0.18;
%     var=u1; varName='$\tilde{u}$'; varUnit='m s^{-1}'; cm='fill_bluewhitered'; cl=[-1 1]*2e-2; cbar_ticks=[-0.02:0.01:0.02];
%     var=up; varName='$u''$'; varUnit='m s^{-1}'; cm='fill_bluewhitered'; cl=[-1 1]*5e-3; cbar_ticks=[-1 0 1]*5e-3;
%     var=p_k*U/p_f;  varName='$|kU/f|$';   varUnit=''; cm='fill_bluewhitered_contour'; ct=1:10;
    % -------------------------------------------
    var=up; varName='$u''$'; varUnit='m s^{-1}';
    varp=var; varp(varp<=0)= NaN; varp= real(log10( varp)); % sink
    varm=var; varm(varm>=0)= NaN; varm= real(log10(-varm)); % sink
    var=varp; cl=[-5 -2]; cm='fill_red';
%     var=varm; cl=[-5 -2]; cm='fill_blue';
    % -------------------------------------------
    % % Gradient Fr:
    if 0
        islice=[Nx/2-5,Ny/2+1];
        gFr=sqrt((usz.^2+vsz.^2)./N2_xyz);
        ind=find(N2_xyz<=0); 
        if ~isempty(ind)
            fprintf('Buoyancy instability found in %d grids! \n',length(ind))
            gFr(ind)=nan;
        end
        var=gFr*2; varName='$Fr_g$'; varUnit=''; cm='fill_jet_contour'; cl=[0 2]; ct=[1 2]; cbar_ticks=0:1:2;
        fprintf('Max. gradient Fr is %1.4f \n',max(max(max(var))) )
    end
    % -------------------------------------------
    plot_3D3(xc,yc,ZC,zd,var,varName,varUnit,0-p_R0,islice,0,0,cm,cl,ct,cbar_ticks,iFormat)
%     plot_3D4(xc,yc,ZC,zd,varp,varm,varName,varUnit,0-p_R0,islice,0,0,cm,cl,ct,cbar_ticks,iFormat)
end
%% ========================================================================
% Energy
if 1
    figure('Renderer','painters', 'Position',[0 1e4 560*2 420])
    my_xlim=[0 8]*1e-6; my_xtick=(0:4:8)*1e-6;
    n=5;

    subplot(1,n,1)
    plot(engyMKE,zc,'k',engyMPE,zc,'k--')
    title('Mean','Color','k'), xlabel({'(J kg^{-1})'}), ylabel('depth (m)')
    set(gca,'ylim',my_ylim,'ytick',my_ytick,'yticklabel',my_ytick_label)

    subplot(1,n,2)
    plot(engyLKE,zc,'k',engyLPE,zc,'k--')
    title('Lee waves','Color','k'), xlabel({'(J kg^{-1})'})
    set(gca,'ylim',my_ylim,'ytick',my_ytick,'yticklabel',[])
    set(gca,'xlim',my_xlim,'xtick',my_xtick)
    
    subplot(1,n,3)
    plot(engyFKE,zc,'k',engyFPE,zc,'k--')
    title('Free waves','Color','k'), xlabel({'(J kg^{-1})'})
    yline(-800,'r')
    ratio_escape=sum(engyFKE(156:end)+engyFPE(156:end))/sum(engyFKE+engyFPE)
    set(gca,'ylim',my_ylim,'ytick',my_ytick,'yticklabel',[])
    set(gca,'xlim',my_xlim,'xtick',my_xtick)
    legend('KE', 'APE','Location','northeast')

    subplot(1,n,4)
    plot(log10(engyFKE),zc,'k',log10(engyFPE),zc,'k--')
    title('log-scale','Color','k'), xlabel({'(J kg^{-1})'})
    yline(-800,'r')
    set(gca,'ylim',my_ylim,'ytick',my_ytick,'yticklabel',[])

    subplot(1,n,5)
    plot(engyFKE./engyFPE,zc,'r')
    title('KE/APE','Color','k')
    yline(-800,'r')
    set(gca,'xlim',[0 20])
    set(gca,'ylim',my_ylim,'ytick',my_ytick,'yticklabel',[])

    sgtitle('Kinetic and available potential energies','Color','k','FontSize',20,'FontWeight','bold')
    saveas(gcf,'energy.eps','epsc')
end
%% ========================================================================
clear CDF1 islice cm cl ct cbar_ticks iFormat varName varUnit n
clear my_xlim my_xtick my_ylim my_ytick my_ytick_label
