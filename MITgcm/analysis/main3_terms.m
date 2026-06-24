clear, close all, addpath('basic/')
set(0,'defaultAxesFontSize',16), set(0,'DefaultLineLineWidth',1.5);
set(groot,'defaultAxesXGrid','on'), set(groot,'defaultAxesYGrid','on')
load('data0_frame.mat','nx','ny','Nz','yc','ZC','p_g','p_R0','p_N','dz')
load('data2_time_average.mat')
iPlot=1; iSavePlot=1;
% =========================================================================
%%                          Pressure-work Terms
% =========================================================================
wf=w(:,:,2:end); Wf=mean(wf,1); wf1=wf-repmat(Wf,nx,1); % remove surface zl=0
pfz=find_face(p); Pfz=mean(pfz,1); pfz1=pfz-repmat(Pfz,nx,1);

% wfpf_m=squeeze(Wf.*Pfz);% mean pressure-work
% divZ=nan(ny,Nz-2);
% for iz=1:Nz-2, divZ(:,iz)=wfpf_m(:,iz+1)-wfpf_m(:,iz); end
% termMP=mean(divZ/dz,1);

wfpf_w=squeeze(mean(wf1.*pfz1,1)); % wave pressure-work
divZ=nan(ny,Nz-2);
for iz=1:Nz-2, divZ(:,iz)=wfpf_w(:,iz+1)-wfpf_w(:,iz); end
termIP=mean(divZ/dz,1);

termIPrs=zeros(1,Nz); termIPrs(2:end-1)=termIP;
clear p iz divZ pfz Pfz pfz1 wf Wf wf1 wfpf_m wfpf_w termMP termIP
% =========================================================================
%%                            Find Buoyancy
% =========================================================================
rho_1D=reshape(rho,nx*ny*Nz,1);
rho_1D_sort=sort(rho_1D,'ascend'); 
rho_star=reshape(rho_1D_sort,nx,ny,Nz); % denser in the SouthWest
b=-p_g*(rho-rho_star)/p_R0; % buoyancy anomaly
% rho_star=mean(mean(rho_star,1),2); % make rho_star a function of z only
% Nsquare=-p_g*diffxy(ZC,rho_star,3,1)/p_R0; Nsquare=squeeze(Nsquare)';
clear rho_1D rho_1D_sort rho_star rho
% =========================================================================
%%                           Decomposition
% =========================================================================
U=mean(u,1); u1=u-repmat(U,nx,1); U=squeeze(U);
V=mean(v,1); v1=v-repmat(V,nx,1); V=squeeze(V);
W=mean(w,1); w1=w-repmat(W,nx,1); W=squeeze(W);
B=mean(b,1); b1=b-repmat(B,nx,1); B=squeeze(B);
B([1 end],:)=0; B(:,end)=0; % remove large values at meridional bounds and free surface
% termIBuo=squeeze(mean(mean(w1.*b1,1),2))';
% =========================================================================
%%                             Energies
% =========================================================================
% Mean energy
enrgMKE_yz =.5*U.^2;
enrgMPE_yz =.5*B.^2/p_N^2;   
enrgMKE    =mean(enrgMKE_yz,1);
enrgMPE    =mean(enrgMPE_yz,1);
% Wave energy
enrgIKE_xyz=.5*(u1.^2+v1.^2+w1.^2);
enrgIPE_xyz=.5* b1.^2/p_N^2;
enrgIKE_yz =squeeze(mean(enrgIKE_xyz,1));
enrgIPE_yz =squeeze(mean(enrgIPE_xyz,1));
enrgIKE    =squeeze(mean(enrgIKE_yz ,1));
enrgIPE    =squeeze(mean(enrgIPE_yz ,1));
% Total energy
enrgTKE_xyz=.5*(u.^2+v.^2+w.^2);
enrgTPE_xyz=.5* b.^2/p_N^2;
enrgTKE_yz =squeeze(mean(enrgTKE_xyz,1));
enrgTPE_yz =squeeze(mean(enrgTPE_xyz,1));

if iPlot
    figure, subplot(121)
    plot(enrgMKE(1:end-1),ZC(1:end-1),'k' ,enrgMPE(1:end-1),ZC(1:end-1),'k--'), hold on
    xlabel('(J/kg)'), ylabel('$z$ (m)','Interpreter','latex'), title('Jet')

    subplot(122)
    plot(enrgIKE(1:end-1),ZC(1:end-1),'k-',enrgIPE(1:end-1),ZC(1:end-1),'k--'), hold on
    xlabel('(J/kg)'), yticklabels([]), title('Wave')
    legend('KE','APE')
    sgtitle('Vertical profile of energies','FontSize',20,'FontWeight','bold')
    if iSavePlot, saveas(gcf,'energy.png'), end
end
clear enrgTKE_xyz enrgTPE_xyz enrgIKE_xyz enrgIPE_xyz enrgMKE_yz enrgMPE_yz
% =========================================================================
%%                        Exchange & Drag Terms
% =========================================================================
F12=squeeze(mean(u1.*v1,1)); F13=squeeze(mean(u1.*w1,1));
F22=squeeze(mean(v1.*v1,1)); F23=squeeze(mean(v1.*w1,1)); F33=squeeze(mean(w1.*w1,1));
M2 =squeeze(mean(b1.*v1,1)); M3 =squeeze(mean(b1.*w1,1));

Uy=diffxy(yc,U,1,1);  Uz=diffxy(ZC,U,2,1);
Vy=diffxy(yc,V,1,1);  Vz=diffxy(ZC,V,2,1);
Wy=diffxy(yc,W,1,1);  Wz=diffxy(ZC,W,2,1);
By=diffxy(yc,B,1,1);  Bz=diffxy(ZC,B,2,1);

termIExc=F12.*Uy+F13.*Uz+F22.*Vy+F23.*Vz+F23.*Wy+F33.*Wz+(M2.*By+M3.*Bz)/p_N^2;
termIExc=mean(termIExc,1);
termMDrg=diffxy(ZC,F13.*U,2,1)+diffxy(ZC,F23.*V,2,1)+diffxy(ZC,F33.*W,2,1); 
termMDrg=mean(termMDrg,1);
clear F12 F13 F22 F23 F33 M2 M3
% =========================================================================
%%                          Advection Terms
% =========================================================================
termTAdv_u=termTAdv_u-termTCor_u; termTAdv_v=termTAdv_v-termTCor_v; % - uj dui/dxj, remove Coriolis term
termTAdv_uu0=squeeze(mean(mean(termTAdv_u.*u +termTAdv_v.*v ,1),2))'; % uj dui/dxj
termTAdv_uu1=squeeze(mean(mean(termTAdv_u.*u1+termTAdv_v.*v1,1),2))'; % uj dui/dxj

termMAdv_T=W.*diffxy(ZC,enrgTKE_yz+enrgTPE_yz,2,1);
termMAdv_I=W.*diffxy(ZC,enrgIKE_yz+enrgIPE_yz,2,1);
termMAdv_T=squeeze(mean(termMAdv_T,1));
termMAdv_I=squeeze(mean(termMAdv_I,1));
termIAdv0 =termTAdv_uu0-termMAdv_T-termMDrg ;
termIAdv1 =termTAdv_uu1-termMAdv_I-termIExc;
clear termTAdv_u termTAdv_v termTCor_u termTCor_v termTAdv_uu0 termTAdv_uu1 termMAdv_T termMAdv_I
clear enrgTKE_yz enrgTPE_yz enrgIKE_yz enrgIPE_yz
% =========================================================================
%%                           Dissipation Terms
% =========================================================================
termIDis=termIDis_u.*u1+termIDis_v.*v1;
termIDis=squeeze(mean(mean(termIDis,1),2))';
clear termIDis_u termIDis_v
% =========================================================================
%%                             All Terms
% =========================================================================
if iPlot
    figure
    plot(-termIPrs ,ZC,'k-', termMDrg ,ZC,'k--',...
         -termIExc ,ZC,'b-',...%-termIAdv0,ZC,'g-',-termIAdv1,ZC,'g--',...
          termIDis ,ZC,'r-')
    % legend('Pressure-work','Drag','Exchange','Self advection 0','Self advection 1','Dissipation')
    legend('Pressure-work','Drag','Exchange','Dissipation')
    xlabel('(W/kg)'), ylabel('$z$ (m)','interpreter','latex'), title('Terms')
    if iSavePlot, saveas(gcf,'terms.png'), end
end
clear iT nx ny Nz yc ZC dz p_g p_R0 p_N
clear u u1 Uy Uz v v1 V Vy Vz w w1 W Wy Wz b b1 B By Bz
clear enrgIKE enrgIPE enrgMKE enrgMPE % Nsquare
clear iPlot iSavePlot
save('data3_terms.mat')