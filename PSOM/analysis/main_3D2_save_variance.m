clear, %close all
addpath(genpath(pwd)), addpath('..')
p_g=9.81; p_Nf=0; p_R0=1027;
load('3D_data_frame.mat'), load('3D_data_steady.mat')

[upup,upvp,upwp,vpvp,vpwp,wpwp,bpup,bpvp,bpwp,bpbp]=deal(zeros(Nx,Ny,Nz-p_Nf  ));
[outAdT,   outAdF,   outDiT,   outDiF,   outFEwp  ]=deal(zeros(Nx,Ny,Nz-p_Nf  ));
[outReT_ke,outReF_ke,outReT_pe,outReF_pe]          =deal(zeros(   Ny,Nz-p_Nf  ));
[wfpf,   wfppfp]                                   =deal(zeros(Nx,Ny,Nz-p_Nf+1));

% =========================================================================
%%                      Start loop for time steps
% =========================================================================
for it=1:length(Nstep_array)
    Nstep=Nstep_array(it);
    readCDF
    % Perturbations
    up=u-us; vp=v-vs; wp=w-ws; bp=b-bs; wfp=wf-wfs; pfp=pf-pfs;
    outReup=outReu-outReus;
    outRebp=outReb-outRebs;
    outAdup=outAdu-outAdus;
    outAdvp=outAdv-outAdvs;
    outAdwp=outAdw-outAdws;
    outAdbp=outAdb-outAdbs;
    outDiup=outDiu-outDius;
    outDivp=outDiv-outDivs;
    outDiwp=outDiw-outDiws;
    outDibp=outDib-outDibs;
    % ---------------------------------------------------------------------    
    % Perturbation variance
    upup=upup+up.*up; upvp=upvp+up.*vp; upwp=upwp+up.*wp;
    vpvp=vpvp+vp.*vp; vpwp=vpwp+vp.*wp; wpwp=wpwp+wp.*wp;
    bpup=bpup+bp.*up; bpvp=bpvp+bp.*vp; bpwp=bpwp+bp.*wp; bpbp=bpbp+bp.*bp;
    % ---------------------------------------------------------------------    
    % Free-wave energy and self-advection
    FE=(up.*up+vp.*vp+wp.*wp+bp.*bp./N2_xyz)/2; % not cumulate!
    outFEwp=outFEwp+FE.*wp;
    % ---------------------------------------------------------------------
    % Advection, dissipation, restoration, pressure-work
    outAdT   =outAdT    + outAdu .*u  + outAdv .*v  + outAdw .*w  + outAdb .*b ./N2_xyz;
    outAdF   =outAdF    + outAdup.*up + outAdvp.*vp + outAdwp.*wp + outAdbp.*bp./N2_xyz;
    outDiT   =outDiT    + outDiu .*u  + outDiv .*v  + outDiw .*w  + outDib .*b ./N2_xyz;
    outDiF   =outDiF    + outDiup.*up + outDivp.*vp + outDiwp.*wp + outDibp.*bp./N2_xyz;
    outReT_ke=outReT_ke + outReu .*squeeze(mean(u ,1));
    outReF_ke=outReF_ke + outReup.*squeeze(mean(up,1));
    outReT_pe=outReT_pe + outReb .*squeeze(mean(b ,1))./N2_yz;
    outReF_pe=outReF_pe + outRebp.*squeeze(mean(bp,1))./N2_yz;
    wfpf     =wfpf      + wf .*pf;
    wfppfp   =wfppfp    + wfp.*pfp;    
    % ---------------------------------------------------------------------
%     if 0
%         timeDay=floor(p_dt*Nstep/3600/24); timeRes=p_dt*Nstep-timeDay*24*3600;
%         timeHr =floor(timeRes/3600);       timeRes=timeRes-timeHr*3600;
%         timeMin=floor(timeRes/60);         timeSec=timeRes-timeMin*60;
%         time=[timeDay timeHr timeMin timeSec]; 
%    
%         islice=[Nx/2,Ny/2]; iFormat='GIF'; cm='fill_bluewhitered'; 
%         [rho_iso,cl,ct]=deal(nan);
% %         var=u;  varName='$u$';   varUnit='(m s^{-1})';
% %         var=up; varName='$u''$'; varUnit='(m s^{-1})';  cl=[-1 1]*5e-3;
% %         var=vp; varName='$v''$'; varUnit='(m s^{-1})';  cl=[-1 1]*5e-3;
% %         var=wp; varName='$w''$'; varUnit='(m s^{-1})';  cl=[-1 1]*5e-3;
% %         var=bp; varName='$b''$'; varUnit='(m s^{-2})';  cl=[-1 1]*5e-6;
% %         var=FE; varName='$E''$'; varUnit='(J kg^{-1})'; cl=[ 0 1]*5e-5;
% %         var=pv; varName='$PV$';  varUnit='';           %cl=[ 0 1]*5e-5;
% 
%         plot_3D2(xc,yc,ZC,zd,var,varName,varUnit,rho_iso,islice,Nstep,time,cm,cl,ct,iFormat)
%         close, clear var varName varUnit rho_iso islice cm cl ct iFormat 
%         clear time timeDay timeHr timeMin timeSec timeRes timestamp 
%     end
    % ---------------------------------------------------------------------
end % it

% Perturbation variance
upup=upup/Nt; upvp=upvp/Nt; upwp=upwp/Nt;
vpvp=vpvp/Nt; vpwp=vpwp/Nt; wpwp=wpwp/Nt;
bpup=bpup/Nt; bpvp=bpvp/Nt; bpwp=bpwp/Nt; bpbp=bpbp/Nt;
% Free-wave energy and self-advection
outFEwp  =outFEwp  /Nt;
% Advection, dissipation, restoration, pressure-work
outAdT   =outAdT   /Nt;
outAdF   =outAdF   /Nt;
outDiT   =outDiT   /Nt;
outDiF   =outDiF   /Nt;
outReT_ke=outReT_ke/Nt; 
outReF_ke=outReF_ke/Nt; 
outReT_pe=outReT_pe/Nt; 
outReF_pe=outReF_pe/Nt;
wfpf     =wfpf     /Nt;
wfppfp   =wfppfp   /Nt;
%--------------------------------------------------------------------------
clear p_g p_Nf p_R0 it Nstep CDF1 CDF2
clear Jac rho_star N2_xyz N2_yz Nstep_array Nt Nx Ny Nz xc yc zc ZC zd % in '3D_data_frame.mat'
clear u us up v vs vp w ws wp b bs bp wf wfs wfp pf pfs pfp rho FE
clear outAdu outAdus outAdup outAdv outAdvs outAdvp outAdw outAdws outAdwp outAdb outAdbs outAdbp
clear outDiu outDius outDiup outDiv outDivs outDivp outDiw outDiws outDiwp outDib outDibs outDibp
clear outReu outReus outReup outReb outRebs outRebp
% -------------------------------------------------------------------------
save('3D_data_variance.mat') % 21 variables
disp('Done!')
