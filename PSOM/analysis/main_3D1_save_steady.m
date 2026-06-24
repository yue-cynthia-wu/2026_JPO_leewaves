clear, %close all
addpath(genpath(pwd)), addpath('..')
set(0,'defaultAxesFontSize',16), set(0,'DefaultLineLineWidth',1.5);
p_g=9.81; p_Nf=0; p_R0=1027;
% Nstep_array=7200+(1:30:30*48*10); % 480 time steps, 10 days
% Nstep_array=7200+(1:30:30*48*10/4*3); % 360 time steps, 7.5 days
% Nstep_array=7200+(1:30:30*48*10/3*2); % 320 time steps, 6.67 days
% Nstep_array=7200+(1:30:30*48*10/3); % 160 time steps, 3.33 days
% Nstep_array=(4:10)*1440; % Day 4 to 10
Nstep_array=(5:8)*1440; % Day 4 to 10

% =========================================================================
%%                        Initial time step
% =========================================================================
CDF0=strcat('lee_full_',sprintf('%05d',0),'.cdf'); %ncdisp(CDF1);
xc=ncread(CDF0,'xc'); xc=xc(2:end-1); 
yc=ncread(CDF0,'yc'); yc=yc(2:end-1); yc=yc-(yc(1)+yc(end))/2;
ZC=ncread(CDF0,'zc'); ZC=ZC(2:end-1,2:end-1,2+p_Nf:end-1);
zc=squeeze(mean(mean(ZC,1),2))';

[Nx,Ny,Nz]=size(ZC); Nt=length(Nstep_array);
ZF=ncread(CDF0,'zf'); zf=squeeze(mean(mean(ZF,1),2))'; 
ZD=squeeze(ZF(2:end-1,2:end-1,2)); zd=squeeze(ZD(:,Ny/2)); % used in plotting
dx=xc(2)-xc(1); dy=yc(2)-yc(1); dz=diff(zf); 
Jac=dx*dy*dz; Jac=Jac(2:end);
%-------------------------------------------------------------------------
rhoini=ncread(CDF0,'rho'); rhoini=rhoini(2:end-1,2:end-1,2:end-1);
rho_1D=reshape(rhoini, Nx*Ny*(Nz+p_Nf),1); % rho_1D=reshape(rho, Nx*Ny*Nz,1);
rho_1D_sort=sort(rho_1D,'descend');
rho_star=reshape(rho_1D_sort, Nx,Ny,Nz+p_Nf); % denser in the SouthWest
rho_star=mean(mean(rho_star,1),2); % make rho_star a function of z only
rho_star=repmat(rho_star, Nx,Ny); % make it the same size as rho, large value at bottom!
N2_xyz=-p_g*diffxy(zc,rho_star,3,1)/p_R0; N2_yz=squeeze(mean(N2_xyz,1)); 

clear CDF0 zf ZF ZD dx dy dz rhoini rho_1D rho_1D_sort
save('3D_data_frame.mat','Jac','rho_star','N2_xyz','N2_yz','Nstep_array',...
                         'Nt','Nx','Ny','Nz','xc','yc','zc','ZC','zd') % 14 variables

% =========================================================================
%%                      Start loop for time steps
% =========================================================================
[us,vs,ws,bs]                    =deal(zeros(Nx,Ny,Nz-p_Nf  ));
[outAdus,outAdvs,outAdws,outAdbs]=deal(zeros(Nx,Ny,Nz-p_Nf  ));
[outDius,outDivs,outDiws,outDibs]=deal(zeros(Nx,Ny,Nz-p_Nf  ));
[outReus,outRebs]                =deal(zeros(   Ny,Nz-p_Nf  ));
[wfs,pfs]                        =deal(zeros(Nx,Ny,Nz-p_Nf+1));
%  ufs                           =deal(zeros(Nx+1,Ny,Nz-p_Nf));
%  vfs                           =deal(zeros(Nx,Ny+1,Nz-p_Nf));

for it=1:length(Nstep_array)
    Nstep=Nstep_array(it);
    readCDF
    us=us+u;
    vs=vs+v;
    ws=ws+w;
    bs=bs+b;
%     ufs=ufs+wf;
%     vfs=vfs+wf;
    wfs=wfs+wf;
    pfs=pfs+pf;
    outAdus=outAdus+outAdu;
    outAdvs=outAdvs+outAdv;
    outAdws=outAdws+outAdw;
    outAdbs=outAdbs+outAdb;
    outDius=outDius+outDiu;
    outDivs=outDivs+outDiv;
    outDiws=outDiws+outDiw;
    outDibs=outDibs+outDib;
    outReus=outReus+outReu;
    outRebs=outRebs+outReb;
end % it

us=us/Nt;
vs=vs/Nt;
ws=ws/Nt;
bs=bs/Nt;
% ufs=ufs/Nt;
% vfs=vfs/Nt;
wfs=wfs/Nt;
pfs=pfs/Nt;
outAdus=outAdus/Nt;
outAdvs=outAdvs/Nt;
outAdws=outAdws/Nt;
outAdbs=outAdbs/Nt;
outDius=outDius/Nt;
outDivs=outDivs/Nt;
outDiws=outDiws/Nt;
outDibs=outDibs/Nt;
outReus=outReus/Nt;
outRebs=outRebs/Nt;

clear p_g p_Nf p_R0 it Nstep CDF1 CDF2
clear u v w rho b uf vf wf pf
clear outAdu  outAdv  outAdw  outAdr  outReu  outRer  
clear outDiuh outDivh outDiwh outDibh outDiuv outDivv outDiwv outDibv
% -------------------------------------------------------------------------
save('3D_data_steady.mat','us','vs','ws','bs','wfs','pfs',...
                          'outAdus','outAdvs','outAdws','outAdbs',...
                          'outDius','outDivs','outDiws','outDibs',...
                          'outReus','outRebs') % 16 variables
disp('Done!')
