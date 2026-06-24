clear,close all
% addpath("./basics/")
set(0,'defaultAxesFontSize',16), set(0,'DefaultLineLineWidth',.5)
set(groot,'defaultAxesXGrid','on'), set(groot,'defaultAxesYGrid','on')

p_g=9.81; p_R0=1027; p_f=1.3e-4;    p_n=1e-3;
p_Nf=15;  p_dt=60;   p_k=2*pi/1200; p_rest=1/(86400); 
iBiharmonic=1; p_nux=125; p_nuy=125; p_nuz=1e-4;
iPlot=0;

load('3D_data_frame.mat'), 
load('3D_data_steady.mat','us','vs','ws','bs','wfs','pfs','outReus','outRebs',...
                          'outAdus','outAdvs','outAdws','outAdbs')
load('3D_data_variance.mat')

%% ========================================================================
% Zonal decomposition
U=mean(us,1); u1=us-repmat(U,Nx,1); U=squeeze(U); 
V=mean(vs,1); v1=vs-repmat(V,Nx,1); V=squeeze(V); 
W=mean(ws,1); w1=ws-repmat(W,Nx,1); W=squeeze(W); 
B=mean(bs,1); b1=bs-repmat(B,Nx,1); B=squeeze(B);

%% ========================================================================
% Steady shear
usx=diffxy(xc,us,1,1); usy=diffxy(yc,us,2,1); usz=diffxy(zc,us,3,1);
vsx=diffxy(xc,vs,1,1); vsy=diffxy(yc,vs,2,1); vsz=diffxy(zc,vs,3,1);
wsx=diffxy(xc,ws,1,1); wsy=diffxy(yc,ws,2,1); wsz=diffxy(zc,ws,3,1);
bsx=diffxy(xc,bs,1,1); bsy=diffxy(yc,bs,2,1); bsz=diffxy(zc,bs,3,1);

% Mean shear
Uy=diffxy(yc,U,1,1); Uz=diffxy(zc,U,2,1);
Vy=diffxy(yc,V,1,1); Vz=diffxy(zc,V,2,1);
Wy=diffxy(yc,W,1,1); Wz=diffxy(zc,W,2,1);
By=diffxy(yc,B,1,1); Bz=diffxy(zc,B,2,1);

% Lee-wave shear
u1x=diffxy(xc,u1,1,1); u1y=diffxy(yc,u1,2,1); u1z=diffxy(zc,u1,3,1);
v1x=diffxy(xc,v1,1,1); v1y=diffxy(yc,v1,2,1); v1z=diffxy(zc,v1,3,1);
w1x=diffxy(xc,w1,1,1); w1y=diffxy(yc,w1,2,1); w1z=diffxy(zc,w1,3,1);
b1x=diffxy(xc,b1,1,1); b1y=diffxy(yc,b1,2,1); b1z=diffxy(zc,b1,3,1);

% Zonally averaged lee-wave fluxes
u1v1=squeeze(mean(u1.*v1,1)); u1w1=squeeze(mean(u1.*w1,1));
v1v1=squeeze(mean(v1.*v1,1)); v1w1=squeeze(mean(v1.*w1,1)); w1w1=squeeze(mean(w1.*w1,1));
b1v1=squeeze(mean(b1.*v1,1)); b1w1=squeeze(mean(b1.*w1,1));

% Zonally & time-averaged free-wave fluxes
upvp_bar=squeeze(mean(upvp,1)); upwp_bar=squeeze(mean(upwp,1));
vpvp_bar=squeeze(mean(vpvp,1)); vpwp_bar=squeeze(mean(vpwp,1)); wpwp_bar=squeeze(mean(wpwp,1));
bpvp_bar=squeeze(mean(bpvp,1)); bpwp_bar=squeeze(mean(bpwp,1));

%% ========================================================================    
% Energy
engySKE_xyz=.5*(us.^2+vs.^2+ws.^2);      engySPE_xyz=.5*bs.^2./N2_xyz;  
engyMKE_yz =.5* U.^2;                    engyMPE_yz =.5*B.^2 ./N2_yz ;
engyLKE_xyz=.5*(u1.^2+v1.^2+w1.^2);      engyLPE_xyz=.5*b1.^2./N2_xyz;  
engyFKE_xyz=.5*(upup +vpvp +wpwp );      engyFPE_xyz=.5*bpbp ./N2_xyz; 
% -----------------------------------------------------------------
engyLKE_yz=squeeze(mean(engyLKE_xyz,1)); engyLPE_yz=squeeze(mean(engyLPE_xyz,1));  
engyFKE_yz=squeeze(mean(engyFKE_xyz,1)); engyFPE_yz=squeeze(mean(engyFPE_xyz,1));

engySKE=squeeze(mean(mean(engySKE_xyz,1),2))'; engySPE=squeeze(mean(mean(engySPE_xyz,1),2))';  
engyMKE=mean(engyMKE_yz,1);                    engyMPE=mean(engyMPE_yz,1);           
engyLKE=mean(engyLKE_yz,1);                    engyLPE=mean(engyLPE_yz,1);  
engyFKE=mean(engyFKE_yz,1);                    engyFPE=mean(engyFPE_yz,1);

if iPlot
    figure
    subplot(141),plot(engySKE,zc,engySPE,zc,...
                      engyMKE+engyLKE,zc,'--',engyMPE+engyLPE,zc,'--')
    title('Steady')

    subplot(142),plot(engyMKE,zc,engyMPE,zc)
    title('Mean')

    subplot(143),plot(engyLKE,zc,engyLPE,zc)
    title('Lee-wave')

    subplot(144),plot(engyFKE,zc,engyFPE,zc)
    title('Free-wave')
    sgtitle('Energies')
end
save("3D_data_terms.mat",'engySKE','engySPE','engyMKE','engyMPE','engyLKE','engyLPE','engyFKE','engyFPE')
% =========================================================================
%%                            Exchange Terms
% =========================================================================
% Steady-Free wave exchange
termExSF=usx.*upup+usy.*upvp+usz.*upwp+...
         vsx.*upvp+vsy.*vpvp+vsz.*vpwp+...
         wsx.*upwp+wsy.*vpwp+wsz.*wpwp+...
        (bsx.*bpup+bsy.*bpvp+bsz.*bpwp)./N2_xyz; 

% Mean-Lee wave exchange
termExML=Uy.*u1v1+Uz.*u1w1+Vy.*v1v1+Vz.*v1w1+Wy.*v1w1+Wz.*w1w1+...
        (By.*b1v1+Bz.*b1w1)./N2_yz; 

% Mean-Free wave exchange
termExMF=Uy.*upvp_bar+Uz.*upwp_bar+Vy.*vpvp_bar+Vz.*vpwp_bar+Wy.*vpwp_bar+Wz.*wpwp_bar+...
        (By.*bpvp_bar+Bz.*bpwp_bar)./N2_yz; 

% Lee-Free wave exchange
termExLF=u1x.*upup+u1y.*upvp+u1z.*upwp+...
         v1x.*upvp+v1y.*vpvp+v1z.*vpwp+...
         w1x.*upwp+w1y.*vpwp+w1z.*wpwp+...
        (b1x.*bpup+b1y.*bpvp+b1z.*bpwp)./N2_xyz; 
% -----------------------------------------------------------------
termExSF=squeeze(mean(mean(termExSF,1),2))';
termExML=mean(termExML,1); 
termExMF=mean(termExMF,1); 
termExLF=squeeze(mean(mean(termExLF,1),2))';

if iPlot
    figure
    subplot(141),plot( termExSF,zc,'g',termExMF+termExLF,zc,'m--')
    xlim([-1 1]*5e-10), title('Steady')

    subplot(142),plot( termExML,zc,'r', termExMF,zc,'g')
    xlim([-1 1]*5e-10), title('Mean')

    subplot(143),plot(-termExML,zc,'b',termExLF,zc,'g')
    xlim([-1 1]*5e-10), title('Lee-wave')

    subplot(144),plot(-termExSF,zc,'k',-termExMF,zc,'b',-termExLF,zc,'r')
    xlim([-1 1]*5e-10), title('Free-wave')
    sgtitle('Exchange')
end
save("3D_data_terms.mat",'termExSF','termExML','termExMF','termExLF','-append')
% =========================================================================
%%                             Drag Terms
% =========================================================================
% Steady-Free wave drag
termDrSF=diffxy(zc,(us.*upwp+vs.*vpwp+ws.*wpwp+bs.*bpwp./N2_xyz),3,1); 

% Mean-Lee wave drag
termDrML=diffxy(zc,(U.*u1w1+V.*v1w1+W.*w1w1+B.*b1w1./N2_yz),2,1); 

% Mean-Free wave drag
termDrMF=diffxy(zc,(U.*upwp_bar+V.*vpwp_bar+W.*wpwp_bar+B.*bpwp_bar./N2_yz),2,1); 

% Lee-Free wave drag
termDrLF=diffxy(zc,(u1.*upwp+v1.*vpwp+w1.*wpwp+b1.*bpwp./N2_xyz),3,1); 
% -----------------------------------------------------------------    
termDrSF=squeeze(mean(mean(termDrSF,1),2))';
termDrML=mean(termDrML,1);
termDrMF=mean(termDrMF,1);
termDrLF=squeeze(mean(mean(termDrLF,1),2))';

if iPlot
    figure
    subplot(131),plot(termDrSF,zc,'g',termDrMF+termDrLF,zc,'m--')
    xlim([-1 1]*5e-11), title('Steady')

    subplot(132),plot(termDrML,zc,'r', termDrMF,zc,'g')
    xlim([-1 1]*5e-10), title('Mean')

    subplot(133),plot(termDrLF,zc,'g')
    xlim([-1 1]*5e-11), title('Lee-wave')
    sgtitle('Drag')
end
save('3D_data_terms.mat','termDrSF','termDrML','termDrMF','termDrLF','-append')
% =========================================================================
%%                         Advection Terms
% =========================================================================    
% termAdSS=ws.*diffxy(zc,engySKE_xyz+engySPE_xyz,3,1);
termAdSF=ws.*diffxy(zc,engyFKE_xyz+engyFPE_xyz,3,1);
% termAdMM=W .*diffxy(zc,engyMKE_yz +engyMPE_yz ,2,1);
termAdML=W .*diffxy(zc,engyLKE_yz +engyLPE_yz ,2,1);
termAdMF=W .*diffxy(zc,engyFKE_yz +engyFPE_yz ,2,1);
% termAdLL=w1.*diffxy(zc,engyLKE_xyz+engyLPE_xyz,3,1); 
termAdLF=w1.*diffxy(zc,engyFKE_xyz+engyFPE_xyz,3,1);   
% termAdFF=    diffxy(zc,outFEwp                ,3,1);   
% -----------------------------------------------------------------
% termAdSS=squeeze(mean(mean(termAdSS,1),2))';
termAdSF=squeeze(mean(mean(termAdSF,1),2))';
% termAdMM=mean(termAdMM,1); 
termAdML=mean(termAdML,1);
termAdMF=mean(termAdMF,1);
% termAdLL=squeeze(mean(mean(termAdLL,1),2))';
termAdLF=squeeze(mean(mean(termAdLF,1),2))';
% termAdFF=squeeze(mean(mean(termAdFF,1),2))';
% -----------------------------------------------------------------
outAdT=squeeze(mean(mean(outAdT,1),2))'; % positive in the water column
outAdF=squeeze(mean(mean(outAdF,1),2))';
outAdS=outAdT-outAdF;

outAdS1=outAdus.*us+outAdvs.*vs+outAdws.*ws+outAdbs.*bs./N2_xyz;
outAdS1=squeeze(mean(mean(outAdS1,1),2))';
termAdSS1=outAdS1-termDrSF+termExSF;
termAdSS0=outAdS -termDrSF+termExSF;
termAdFF0=outAdF -termAdSF-termExSF;
% -----------------------------------------------------------------
outAdU=mean(outAdus,1);
outAdV=mean(outAdvs,1);
outAdW=mean(outAdws,1);
outAdB=mean(outAdbs,1);

outAdus1=outAdus-repmat(outAdU,Nx,1);
outAdvs1=outAdvs-repmat(outAdV,Nx,1);
outAdws1=outAdws-repmat(outAdW,Nx,1);
outAdbs1=outAdbs-repmat(outAdB,Nx,1);

outAdL=outAdus1.*u1+outAdvs1.*v1+outAdws1.*w1+outAdbs1.*b1./N2_xyz;
outAdL=squeeze(mean(mean(outAdL,1),2))'-termDrLF+termExLF;
termAdLL0=outAdL-termAdML-termExML;
% -----------------------------------------------------------------
outAdU=squeeze(outAdU);
outAdV=squeeze(outAdV);
outAdW=squeeze(outAdW);
outAdB=squeeze(outAdB);

outAdM=(outAdU.*U+outAdV.*V+outAdW.*W+outAdB.*B./N2_yz);
outAdM=mean(outAdM,1)-termDrMF+termExMF;
termAdMM0=outAdM-termDrML+termExML;
% -----------------------------------------------------------------
if iPlot
    figure
    subplot(141),plot(termAdSS0,zc,'k',termAdSS1,zc,'m--')
    xlim([-1 1]*1e-9), title('Steady')

    subplot(142),plot(termAdMM0,zc,'b')
    xlim([-1 1]*1e-10), title('Mean')

    subplot(143),plot(termAdML,zc,'b',termAdLL0,zc,'r')
    xlim([-1 1]*1e-9), title('Lee-wave')

    subplot(144),plot(termAdMF,zc,'b',termAdLF,zc,'r',termAdFF0,zc,'g')
    xlim([-1 1]*1e-9), title('Free-wave')
    sgtitle('Advection')
end

figure, plot(outAdT-outAdS-outAdF,zc)
figure, plot(outAdS-termAdSS0-termDrSF+termExSF,zc)
figure, plot(termAdSS0-outAdM-outAdL,zc)
figure, plot(outAdM-termAdMM0-termDrML+termExML,zc)
figure, plot(outAdL-termAdLL0-termAdML-termExML,zc)

save("3D_data_terms.mat",'termAdSS0','termAdSF' ,...
                         'termAdMM0','termAdML','termAdMF',...
                         'termAdLL0','termAdLF','termAdFF0','-append')
clear outAdU   outAdV   outAdW   outAdB
clear outAdus1 outAdvs1 outAdws1 outAdbs1
clear outAdS outAdS1 outAdM outAdL outAdF
% =========================================================================
%%                        Pressure-work Terms
% =========================================================================
Wf=mean(wfs,1); wf1=wfs-repmat(Wf,Nx,1);
Pf=mean(pfs,1); pf1=pfs-repmat(Pf,Nx,1);

% Steady pressure work 0
wfspfs=squeeze(mean(wfpf-wfppfp,1)); % zonally averaged
divZ=zeros(Ny,Nz);
for iz=1:Nz, divZ(:,iz)=(wfspfs(:,iz+1)-wfspfs(:,iz))/Jac(iz); end
termPrS0=divZ/p_R0; termPrS0=mean(termPrS0,1); 

% Steady pressure work
wfspfs=squeeze(mean(wfs.*pfs,1)); % zonally averaged
divZ=zeros(Ny,Nz);
for iz=1:Nz, divZ(:,iz)=(wfspfs(:,iz+1)-wfspfs(:,iz))/Jac(iz); end
termPrS=divZ/p_R0; termPrS=mean(termPrS,1); 

% Mean pressure work    
WfPf=squeeze(Wf.*Pf);
divZ=zeros(Ny,Nz);
for iz=1:Nz, divZ(:,iz)=(WfPf(:,iz+1)-WfPf(:,iz))/Jac(iz); end
termPrM=divZ/p_R0; termPrM=mean(termPrM,1);      

% Lee-wave pressure work
wf1pf1=squeeze(mean(wf1.*pf1,1)); 
divZ=zeros(Ny,Nz);
for iz=1:Nz, divZ(:,iz)=(wf1pf1(:,iz+1)-wf1pf1(:,iz))/Jac(iz); end
termPrL=divZ/p_R0; termPrL=mean(termPrL,1);

% Free-wave pressure work 0
wfppfp=squeeze(mean(wfppfp,1)); % Read from variance.mat
divZ=zeros(Ny,Nz);
for iz=1:Nz, divZ(:,iz)=(wfppfp(:,iz+1)-wfppfp(:,iz))/Jac(iz); end
termPrF=divZ/p_R0; termPrF=mean(termPrF,1);

clear ix iz divZ pfs Pf pf1 wfs Wf wf1 wfspfs WfPf wf1pf1 wfppfp

if iPlot
    figure
    subplot(141),plot(termPrS,zc,'k',termPrS0,zc,'g--',termPrM+termPrL,zc,'m--')
    xlim([-1 1]*5e-10), title('Steady')

    subplot(142),plot(termPrM,zc,'k')
    xlim([-1 1]*5e-10), title('Mean')

    subplot(143),plot(termPrL,zc,'k')
    xlim([-1 1]*5e-10), title('Lee-wave')

    subplot(144),plot(termPrF,zc,'k')
    xlim([-1 1]*5e-11), title('Free-wave')
    sgtitle('Pressure-work')
end
save('3D_data_terms.mat','termPrS','termPrM','termPrL','termPrF','-append')
% =========================================================================
%%                          Restoration Terms
% =========================================================================
termReS_ke =mean(outReus.*U,1);
termReS_pe =mean(outRebs.*B./N2_yz,1);
termReS_ke0=mean(outReT_ke-outReF_ke,1); 
termReS_pe0=mean(outReT_pe-outReF_pe,1);
termReF_ke =mean(outReF_ke,1); 
termReF_pe =mean(outReF_pe,1);

if iPlot
    figure
    subplot(121),plot(termReS_ke ,zc,     termReS_pe ,zc,...
                      termReS_ke0,zc,'--',termReS_pe0,zc,'--')
    xlim([-1 1]*5e-10), title('Steady')

    subplot(122),plot(termReF_ke,zc,'k-',termReF_pe,zc,'k--')
    xlim([-1 1]*5e-11), title('Free-wave')
    sgtitle('Restoration')
end
save('3D_data_terms.mat','termReS_ke','termReS_pe','termReF_ke','termReF_pe','-append')
% =========================================================================
%%                           Dissipation Terms
% =========================================================================
termDiL0=squeeze(mean(mean(outDiT-outDiF,1),2))';
termDiF0=squeeze(mean(mean(outDiF,1),2))';
% -----------------------------------------------------------------    
% Steady dissipation rate
if iBiharmonic
    u1xxxx=diffxy(xc,us,1,4); u1yyyy=diffxy(yc,us,2,4);
    v1xxxx=diffxy(xc,vs,1,4); v1yyyy=diffxy(yc,vs,2,4);
    w1xxxx=diffxy(xc,ws,1,4); w1yyyy=diffxy(yc,ws,2,4);
    b1xxxx=diffxy(xc,bs,1,4); b1yyyy=diffxy(yc,bs,2,4);

    termDiSh=-us.*(p_nux.*u1xxxx+p_nuy.*u1yyyy)...
             -vs.*(p_nux.*v1xxxx+p_nuy.*v1yyyy)...
             -ws.*(p_nux.*w1xxxx+p_nuy.*w1yyyy)...
             -bs.*(p_nux.*b1xxxx+p_nuy.*b1yyyy)./N2_xyz;
else
    u1xx=diffxy(xc,us,1,2);   u1yy=diffxy(yc,us,2,2);
    v1xx=diffxy(xc,vs,1,2);   v1yy=diffxy(yc,vs,2,2);
    w1xx=diffxy(xc,ws,1,2);   w1yy=diffxy(yc,ws,2,2);
    b1xx=diffxy(xc,bs,1,2);   b1yy=diffxy(yc,bs,2,2);

    termDiSh= us.*(p_nux.*u1xx+p_nuy.*u1yy)...
             +vs.*(p_nux.*v1xx+p_nuy.*v1yy)...
             +ws.*(p_nux.*w1xx+p_nuy.*w1yy)...
             +bs.*(p_nux.*b1xx+p_nuy.*b1yy)./N2_xyz;
end
u1zz=diffxy(zc,us,3,2); v1zz=diffxy(zc,vs,3,2); w1zz=diffxy(zc,ws,3,2); 
b1zz=diffxy(zc,bs,3,2); 
termDiSv=p_nuz*(us.*u1zz+vs.*v1zz+ws.*w1zz+bs.*b1zz./N2_xyz);
termDiS=squeeze(mean(mean(termDiSh+termDiSv,1),2))';
% -----------------------------------------------------------------
% Mean dissipation
if iBiharmonic
    Uyyyy=diffxy(yc,U,1,4);
    Vyyyy=diffxy(yc,V,1,4);
    Wyyyy=diffxy(yc,W,1,4); 
    Byyyy=diffxy(yc,B,1,4);   

    termDiMh=-U.*p_nuy.*Uyyyy...
             -V.*p_nuy.*Vyyyy...
             -W.*p_nuy.*Wyyyy...
             -B.*p_nuy.*Byyyy./N2_yz;
else
    Uyy=diffxy(yc,U,1,2);
    Vyy=diffxy(yc,V,1,2);
    Wyy=diffxy(yc,W,1,2);   
    Byy=diffxy(yc,B,1,2); 

    termDiMh= U.*p_nuy.*Uyy...
             +V.*p_nuy.*Vyy...
             +W.*p_nuy.*Wyy...
             +B.*p_nuy.*Byy./N2_yz;         
end
Uzz=diffxy(zc,U,2,2); Vzz=diffxy(zc,V,2,2); Wzz=diffxy(zc,W,2,2); 
Bzz=diffxy(zc,B,2,2); 
termDiMv=p_nuz*(U.*Uzz+V.*Vzz+W.*Wzz+B.*Bzz./N2_yz);
termDiM=mean(termDiMh+termDiMv,1);
% -----------------------------------------------------------------
% Lee-wave dissipation
if iBiharmonic
    u1xxxx=diffxy(xc,u1,1,4); u1yyyy=diffxy(yc,u1,2,4);
    v1xxxx=diffxy(xc,v1,1,4); v1yyyy=diffxy(yc,v1,2,4);
    w1xxxx=diffxy(xc,w1,1,4); w1yyyy=diffxy(yc,w1,2,4);
    b1xxxx=diffxy(xc,b1,1,4); b1yyyy=diffxy(yc,b1,2,4);
    termDiLh=-u1.*(p_nux.*u1xxxx+p_nuy.*u1yyyy)...
             -v1.*(p_nux.*v1xxxx+p_nuy.*v1yyyy)...
             -w1.*(p_nux.*w1xxxx+p_nuy.*w1yyyy)...
             -b1.*(p_nux.*b1xxxx+p_nuy.*b1yyyy)./N2_xyz;
else
    u1xx=diffxy(xc,u1,1,2);   u1yy=diffxy(yc,u1,2,2);
    v1xx=diffxy(xc,v1,1,2);   v1yy=diffxy(yc,v1,2,2);
    w1xx=diffxy(xc,w1,1,2);   w1yy=diffxy(yc,w1,2,2);
    b1xx=diffxy(xc,b1,1,2);   b1yy=diffxy(yc,b1,2,2);
    termDiLh= u1.*(p_nux.*u1xx+p_nuy.*u1yy)...
             +v1.*(p_nux.*v1xx+p_nuy.*v1yy)...
             +w1.*(p_nux.*w1xx+p_nuy.*w1yy)...
             +b1.*(p_nux.*b1xx+p_nuy.*b1yy)./N2_xyz;
end
u1zz=diffxy(zc,u1,3,2); v1zz=diffxy(zc,v1,3,2); w1zz=diffxy(zc,w1,3,2);
b1zz=diffxy(zc,b1,3,2);
termDiLv=p_nuz*(u1.*u1zz+v1.*v1zz+w1.*w1zz+b1.*b1zz./N2_xyz);
termDiL=squeeze(mean(mean(termDiLh+termDiLv,1),2))';
% -----------------------------------------------------------------
if iPlot
    figure
%     subplot(141),plot(termDiL0,zc,'k')%,termDiS,zc,termDiM+termDiL,zc,'--')
%     xlim([-1 1]*2e-11), title('Total')
% 
%     subplot(142),plot(termDiM,zc,'k')
%     xlim([-1 1]*2e-12), title('Mean')
    
    subplot(121),plot(termDiL0,zc,'k')%,termDiL,zc,'--')
    xlim([-1 1]*2e-11), title('Lee-wave')

    subplot(122),plot(termDiF0,zc,'k')
    xlim([-1 1]*2e-11), title('Free-wave')
    sgtitle('Dissipation')
end
save('3D_data_terms.mat','termDiL0','termDiF0','-append')

%% ========================================================================
save('3D_data_velocity.mat','U','V','W','u1','v1','w1','usz','vsz')

clear iPlot iBiharmonic Lv_wave
clear p_dt p_f p_g p_k p_n p_Nf p_nux p_nuy p_nuz p_R0 p_rest % parameters
% '3D_data_frame.mat': 14 variables
clear Jac rho_star N2_xyz N2_yz Nstep_array Nt Nx Ny Nz xc yc zc ZC zd
% '3D_data_steady.mat': 16 variables
clear us vs ws bs wfs pfs
clear outAdus outAdvs outAdws outAdbs outDius outDivs outDiws outDibs outReus outRebs
% '3D_data_variance.mat': 21 variables
clear upup upvp upwp vpvp vpwp wpwp bpup bpvp bpwp bpbp
clear outAdT outAdF outDiT outDiF outReT_ke outReT_pe outReF_ke outReF_pe
clear wfpf wfppfp outFEwp
% -------------------------------------------------------------------------
% Steady shear
clear usx usy usz vsx vsy vsz wsx wsy wsz bsx bsy bsz
% Mean shear
clear U Uy Uyy Uyyyy Uz Uzz V Vy Vyy Vyyyy Vz Vzz W Wy Wyy Wyyyy Wz Wzz B By Byy Byyyy Bz Bzz
% Lee-wave shear
clear u1 u1x u1xx u1xxxx u1y u1yy u1yyyy u1z u1zz
clear v1 v1x v1xx v1xxxx v1y v1yy v1yyyy v1z v1zz
clear w1 w1x w1xx w1xxxx w1y w1yy w1yyyy w1z w1zz
clear b1 b1x b1xx b1xxxx b1y b1yy b1yyyy b1z b1zz
% Fluxes
clear u1v1     u1w1     v1v1     v1w1     w1w1     b1v1     b1w1
clear upvp_bar upwp_bar vpvp_bar vpwp_bar wpwp_bar bpvp_bar bpwp_bar
% Energies
clear engySKE_xyz engySPE_xyz engyMKE_yz  engyMPE_yz
clear engyLKE_xyz engyLPE_xyz engyLKE_yz  engyLPE_yz 
clear engyFKE_xyz engyFPE_xyz engyFKE_yz  engyFPE_yz
% Unused terms
clear termAdSS termAdSS1 termAdMM termAdLL termAdFF
clear termDiSh termDiSv termDiMh termDiMv termDiLh termDiLv termDiS termDiM termDiL
clear termPrS0 termReS_ke0 termReS_pe0
disp('Done!')
