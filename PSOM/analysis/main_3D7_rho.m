clear, close all
addpath(genpath(pwd)), addpath('..'), addpath('basics')
set(0,'defaultAxesFontSize',16), set(0,'DefaultLineLineWidth',1.5);
p_g=9.81; p_Nf=0; p_R0=1027;
Nstep_array=[7200 28800];

% =========================================================================
%%                        Initial time step
% =========================================================================
CDF0=strcat('lee_full_',sprintf('%05d',0),'.cdf'); %ncdisp(CDF0);
ZC=ncread(CDF0,'zc'); ZC=ZC(2:end-1,2:end-1,2+p_Nf:end-1);
zc=squeeze(mean(mean(ZC,1),2))';

[Nx,Ny,Nz]=size(ZC); Nt=length(Nstep_array);
% ZF=ncread(CDF0,'zf'); zf=squeeze(mean(mean(ZF,1),2))'; 
% ZD=squeeze(ZF(2:end-1,2:end-1,2)); zd=squeeze(ZD(:,Ny/2)); % used in plotting
% dx=xc(2)-xc(1); dy=yc(2)-yc(1); dz=diff(zf); 
% Jac=dx*dy*dz; Jac=Jac(2:end);
%-------------------------------------------------------------------------

for it=1:length(Nstep_array)
    Nstep=Nstep_array(it);
    CDF1=strcat('lee_full_',sprintf('%05d',Nstep),'.cdf');
    rho=ncread(CDF1,'rho');    
    rho=rho(2:end-1,2:end-1,2+p_Nf:end-1)-p_R0;
    N2_xyz=-p_g*diffxy(zc,rho,3,1)/p_R0; N2_yz=squeeze(mean(N2_xyz,1)); 
    
    rho_1D=reshape(rho, Nx*Ny*(Nz+p_Nf),1); % rho_1D=reshape(rho, Nx*Ny*Nz,1);
    rho_1D_sort=sort(rho_1D,'descend');
    rho_star=reshape(rho_1D_sort, Nx,Ny,Nz+p_Nf); % denser in the SouthWest
    % rho_star=mean(mean(rho_star,1),2); % make rho_star a function of z only
    % rho_star=repmat(rho_star, Nx,Ny); % make it the same size as rho, large value at bottom!

    % b=-p_g*(rho-rho_star)/p_R0;
    % outAdb=outAdb-w.*diffxy(zc,rho_star,3,1); % subtract background advection;
    % outAdb=outAdb *(-p_g/p_R0);
    
    s=16; l=floor(Nz/s); % Plot histogram of densities at 16 vertical sections
    for i=1%:s
        zlevels=(1:l)+(i-1)*l; % ranges of depth
        rho_plot     =rho(:,:,zlevels);
        rho_star_plot=rho_star(:,:,zlevels);
    
        figure(1000+i), subplot(211), histogram(rho_plot), hold on, title('$\rho(x,y,z)$','Interpreter','latex')
        subplot(212), histogram(rho_star_plot), hold on, title('Flattened $\rho^*(z)$','Interpreter','latex')
        legend('Initial stage','Final stage')
        sgtitle(['Depth',' ',num2str(-zc(zlevels(1))),' m to',' ',num2str(-zc(zlevels(end))),' m'])
    end

    fprintf('Averaged density anomaly            : %.4f \n', mean(rho,'all'))
    fprintf('Averaged density anomaly (flattened): %.4f \n', mean(rho_star,'all'))
end


clear CDF0 CDF1 it Nstep Nstep_array Nx Ny Nz Nt ZC zc s l i zlevels
clear rho_1D rho_1D_sort b N2_xyz N2_yz rho rho_star rho_plot rho_star_plot
disp('Done!')
