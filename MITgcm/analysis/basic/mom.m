clear, close all
set(0,'defaultAxesFontSize',16,'DefaultLineLineWidth',1.5)
set(groot,'defaultAxesXGrid','on','defaultAxesYGrid','on')
load('frame.mat','it','ne','nw','nx','Ny','Nz','xc','yc','zcm1')

Nzm=6; zcm1=zcm1(1:end-Nzm);
filename=strcat('grid.nc'); % ncdisp(filename)
rAw  =ncread(filename,'rAw');   rAw  =  rAw(ne:nw,:            ); % z-face area
drF  =ncread(filename,'drF');   drF  =  drF(        1:end-1-Nzm); % dz
hFacW=ncread(filename,'HFacW'); hFacW=hFacW(ne:nw,:,1:end-1-Nzm); % vertical cell fraction

filename=strcat('terms.nc'); % ncdisp(filename)
termAcl_u=ncread(filename,'AB_gU');    termAcl_u=termAcl_u(ne:nw, :     ,1:end-1-Nzm,end);
termAcl_v=ncread(filename,'AB_gV');    termAcl_v=termAcl_v(ne:nw,1:end-1,1:end-1-Nzm,end);
termAdv_u=ncread(filename,'Um_Advec'); termAdv_u=termAdv_u(ne:nw, :     ,1:end-1-Nzm,end);
termAdv_v=ncread(filename,'Vm_Advec'); termAdv_v=termAdv_v(ne:nw,1:end-1,1:end-1-Nzm,end);
termCor_u=ncread(filename,'Um_Cori');  termCor_u=termCor_u(ne:nw, :     ,1:end-1-Nzm,end);
termCor_v=ncread(filename,'Vm_Cori');  termCor_v=termCor_v(ne:nw,1:end-1,1:end-1-Nzm,end);
termDis_u=ncread(filename,'Um_Diss');  termDis_u=termDis_u(ne:nw, :     ,1:end-1-Nzm,end);
termDis_v=ncread(filename,'Vm_Diss');  termDis_v=termDis_v(ne:nw,1:end-1,1:end-1-Nzm,end);
termPre_u=ncread(filename,'Um_dPhiX'); termPre_u=termPre_u(ne:nw, :     ,1:end-1-Nzm,end);
termPre_v=ncread(filename,'Vm_dPhiY'); termPre_v=termPre_v(ne:nw,1:end-1,1:end-1-Nzm,end);
% termDIm_u=ncread(filename,'VISrI_Um'); termDIm_u=termDIm_u(ne:nw, :     ,1:end-1-Nzm,end);
% termDIm_v=ncread(filename,'VISrI_Vm'); termDIm_v=termDIm_v(ne:nw,1:end-1,1:end-1-Nzm,end);
% termDEx_u=ncread(filename,'VISrE_Um'); termDEx_u=termDEx_u(ne:nw, :     ,1:end-1-Nzm,end);
% termDEx_v=ncread(filename,'VISrE_Vm'); termDEx_v=termDEx_v(ne:nw,1:end-1,1:end-1-Nzm,end);
% term1    =ncread(filename,'Um_AdvRe'); term1    =term1    (ne:nw, :     ,1:end-1-Nzm,end);
% term2    =ncread(filename,'Vm_AdvRe'); term2    =term2    (ne:nw,1:end-1,1:end-1-Nzm,end);
% term1    =ncread(filename,'Um_ImplD'); term1    =term1    (ne:nw, :     ,1:end-1-Nzm,end);
% term2    =ncread(filename,'Vm_ImplD'); term2    =term2    (ne:nw,1:end-1,1:end-1-Nzm,end);

% ADVrE_Um=ncread(filename,'ADVrE_Um'); ADVrE_Um=ADVrE_Um(ne:nw, :     ,1:end-1-Nzm,end);
% ADVrE_Vm=ncread(filename,'ADVrE_Vm'); ADVrE_Vm=ADVrE_Vm(ne:nw,1:end-1,1:end-1-Nzm,end);



termAcl_u=squeeze(mean(mean(termAcl_u,1),2))';
termAcl_v=squeeze(mean(mean(termAcl_v,1),2))';
termAdv_u=squeeze(mean(mean(termAdv_u,1),2))';
termAdv_v=squeeze(mean(mean(termAdv_v,1),2))';
termCor_u=squeeze(mean(mean(termCor_u,1),2))';
termCor_v=squeeze(mean(mean(termCor_v,1),2))';
termDis_u=squeeze(mean(mean(termDis_u,1),2))';
termDis_v=squeeze(mean(mean(termDis_v,1),2))';
termPre_u=squeeze(mean(mean(termPre_u,1),2))';
termPre_v=squeeze(mean(mean(termPre_v,1),2))';

% termDIm_u=squeeze(mean(mean(termDIm_u,1),2))';
% termDIm_v=squeeze(mean(mean(termDIm_v,1),2))';
% termDEx_u=squeeze(mean(mean(termDEx_u,1),2))';
% termDEx_v=squeeze(mean(mean(termDEx_v,1),2))';





if 0
    plot(termDIm_u,zcm1,'--'), hold on
    plot(termDIm_v,zcm1,'--'), hold on
    plot(termDEx_u,zcm1,'--'), hold on
    plot(termDEx_v,zcm1,'--'), hold on
end

if 1
    figure, subplot(121)
    plot(termAdv_u-termCor_u,zcm1,'--'), hold on
    % plot(termAdv_u,zcm1,'--'), hold on
    % plot(termCor_u,zcm1,'--'), hold on
    plot(termDis_u,zcm1,'--')
    % plot(termPre_u,zcm1,'--')
    plot(termAdv_u+termDis_u+termPre_u,zcm1,'k--')
    plot(termAcl_u,zcm1,'k-')
    legend('Adv','Dis','Net','Acc')
    % legend('Adv','Cor','Dis','Pre','Net','Acc')
    xlim([-1 1]*2e-8)
    
    subplot(122)
    plot(termAdv_v-termCor_v,zcm1,'--'), hold on
    % plot(termAdv_v,zcm1,'--'), hold on
    % plot(termCor_v,zcm1,'--'), hold on
    plot(termDis_v,zcm1,'--')
    % plot(termPre_v,zcm1,'--')
    plot(termAdv_v+termDis_v+termPre_v,zcm1,'k--')
    plot(termAcl_v,zcm1,'k-')
    legend('Adv','Dis','Net','Acc')
    xlim([-1 1]*2e-8)
end