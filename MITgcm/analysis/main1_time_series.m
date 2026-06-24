clear, close all, addpath('..')
set(0,'defaultAxesFontSize',16), set(0,'DefaultLineLineWidth',1.5);
set(groot,'defaultAxesXGrid','on'), set(groot,'defaultAxesYGrid','on')
load('data0_frame.mat','iT','nx','ny','ne','nw','ns','nn','Nz','p_g','p_N','p_R0')

[enrgMKE_tz,enrgMPE_tz,enrgIKE_tz,enrgIPE_tz]=deal(zeros(length(iT),Nz));
for it=iT
    % ---------------------------------------------------------------------
    % Center velocity
    filename='state.nc';
    u=ncread(filename,'U'); u=squeeze(u(nw:ne,ns:nn,:,it+1));
    v=ncread(filename,'V'); v=squeeze(v(nw:ne,ns:nn,:,it+1));
    w=ncread(filename,'W'); w=squeeze(w(nw:ne,ns:nn,:,it+1));
    U=mean(u,1); u1=u-repmat(U,nx,1); U=squeeze(U);
    V=mean(v,1); v1=v-repmat(V,nx,1); V=squeeze(V);
    W=mean(w,1); w1=w-repmat(W,nx,1); W=squeeze(W);
    % ---------------------------------------------------------------------
    % Center density
    filename='RHOAnoma.nc';
    rho=ncread(filename,'RHOAnoma'); rho=squeeze(rho(nw:ne,ns:nn,:,it))+p_R0;
    rho_1D=reshape(rho,nx*ny*Nz,1);
    rho_1D_sort=sort(rho_1D,'ascend');
    rho_star=reshape(rho_1D_sort,nx,ny,Nz); % denser in the SouthWest
    b=-p_g*(rho-rho_star)/p_R0; % buoyancy anomaly
    B=mean(b,1); b1=b-repmat(B,nx,1); B=squeeze(B); 
    B([1 end],:)=0; B(:,end)=0; % remove meridional and bottom boundaries
    clear rho_1D rho_1D_sort rho_star rho
    % ---------------------------------------------------------------------
    % Mean energy
    enrgMKE_tz(it,:)=mean(.5*U.^2,1);                 
    enrgMPE_tz(it,:)=mean(.5*B.^2/p_N^2,1);
    enrgIKE_tz(it,:)=squeeze(mean(mean(.5*(u1.^2+v1.^2+w1.^2),1),2));
    enrgIPE_tz(it,:)=squeeze(mean(mean(.5* b1.^2/p_N^2,1),2));
end

% =====================================================================
if 1 % bottom boundary removed in B
    enrgMKE_t=mean(enrgMKE_tz(:,1:end-1),2);
    enrgMPE_t=mean(enrgMPE_tz(:,1:end-1),2);
    enrgIKE_t=mean(enrgIKE_tz(:,1:end-1),2);
    enrgIPE_t=mean(enrgIPE_tz(:,1:end-1),2);

    figure, subplot(121)
    plot(iT,enrgMKE_t,'k-' ), hold on
    plot(iT,enrgMPE_t,'k--')
    xlabel('Day'), ylabel('Jet')

    subplot(122)
    plot(iT,enrgIKE_t,'k-' ), hold on
    plot(iT,enrgIPE_t,'k--')
    xlabel('Day'), ylabel('Wave')
    legend('KE','APE')
    saveas(gcf,'timeseries.png')
end

clear it filename
clear nw ne nn ns nx ny Nz p_g p_N p_R0 % in data0.mat
clear u u1 U Uy Uz v v1 V Vy Vz w w1 W Wy Wz b b1 B By Bz
save('data1_time_series.mat','enrgMKE_tz','enrgMPE_tz','enrgIKE_tz','enrgIPE_tz')