% clear, 
close all
addpath(genpath(pwd)), addpath('..')
set(0,'defaultAxesFontSize',16), set(0,'DefaultLineLineWidth',1.5);
p_g=9.81; p_Nf=0; p_R0=1027;
% Day_array=(0:20)';
Day_array=(0:20)';
Nstep_array=(30*48*Day_array(1) :30*48: 30*48*Day_array(end))'; % every 

% =========================================================================
%%                        Initial time step
% =========================================================================
if 1
    CDF0=strcat('lee_full_',sprintf('%05d',0),'.cdf'); %ncdisp(CDF1);
    xc=ncread(CDF0,'xc'); xc=xc(2:end-1); 
    yc=ncread(CDF0,'yc'); yc=yc(2:end-1); yc=yc-(yc(1)+yc(end))/2;
    ZC=ncread(CDF0,'zc'); ZC=ZC(2:end-1,2:end-1,2+p_Nf:end-1);
    zc=squeeze(mean(mean(ZC,1),2));
    [Nx,Ny,Nz]=size(ZC);
    %-------------------------------------------------------------------------
    [KE,TPE,BPE,APE,res]=deal(zeros(length(Day_array),1));
    [N2_z,N2_star_z]=deal(zeros(length(Day_array),Nz));
    
    for i=1:length(Nstep_array)
        CDF1=strcat('lee_full_',sprintf('%05d',Nstep_array(i)),'.cdf'); %ncdisp(CDF1);
        u  =ncread(CDF1,'u');   u  =  u(2:end-1,2:end-1,2+p_Nf:end-1);
        v  =ncread(CDF1,'v');   v  =  v(2:end-1,2:end-1,2+p_Nf:end-1);
        w  =ncread(CDF1,'w');   w  =  w(2:end-1,2:end-1,2+p_Nf:end-1);
        rho=ncread(CDF1,'rho'); rho=rho(2:end-1,2:end-1,2+p_Nf:end-1);
        rho_z=squeeze(mean(mean(rho,1),2));
        N2_z(i,:)=-p_g*diffxy(zc,rho_z,1,1)/p_R0;
    
        rho_1D=reshape(rho, Nx*Ny*(Nz+p_Nf),1); % rho_1D=reshape(rho, Nx*Ny*Nz,1);
        rho_1D_sort=sort(rho_1D,'descend');
        rho_star=reshape(rho_1D_sort, Nx,Ny,Nz+p_Nf); % denser in the SouthWest
        rho_star_z=squeeze(mean(mean(rho_star,1),2)); % make rho_star_z a function of z only
        N2_star_z(i,:)=-p_g*diffxy(zc,rho_star_z,1,1)/p_R0;
    
        b =-p_g*(rho   -  p_R0)/p_R0; % mean(b ,'all')
        b0=-p_g*(rho_star-p_R0)/p_R0; % mean(b0,'all')
        b1=-p_g*(rho -rho_star)/p_R0; % mean(b1,'all')
        
        KE(i) =squeeze(mean(mean(mean(.5*(u.^2+v.^2+w.^2),1),2),3));
        TPE_z=squeeze(mean(mean(.5* b .^2,1),2))'./N2_z(i,:); TPE(i)=squeeze(mean(TPE_z));
        BPE_z=squeeze(mean(mean(.5* b0.^2,1),2))'./N2_z(i,:); BPE(i)=squeeze(mean(BPE_z));
        APE_z=squeeze(mean(mean(.5* b1.^2,1),2))'./N2_z(i,:); APE(i)=squeeze(mean(APE_z));
    
        res(i)=TPE(i)-BPE(i)-APE(i);
    end
end

%% ========================================================================
if 1 % energy over time
    figure
    subplot(411), plot(Nstep_array/30/48,KE), grid on
    ylabel('J/kg'), title('KE')
    
    subplot(412), plot(Nstep_array/30/48,APE), grid on
    ylabel('J/kg'), title('APE')
    
    subplot(413), plot(Nstep_array/30/48,BPE), grid on
    ylabel('J/kg'), title('BPE')

    subplot(414), plot(Nstep_array/30/48,res), grid on
    xlabel('Day'), ylabel('J/kg'), title('residue')
end
%% ========================================================================
if 0 % net change
    figure
    subplot(411), plot(Nstep_array/30/48, KE-KE(1) ), grid on
    ylabel('J/kg'), title('$\Delta$ KE',  Interpreter='latex')
    
    subplot(412), plot(Nstep_array/30/48,APE-APE(1)), grid on
    ylabel('J/kg'), title('$\Delta$ APE', Interpreter='latex')
    
    subplot(413), plot(Nstep_array/30/48,BPE-BPE(1)), grid on
    ylabel('J/kg'), title('$\Delta$ BPE', Interpreter='latex')

    subplot(414), plot(Nstep_array/30/48,res-res(1)), grid on
    xlabel('Day'), ylabel('J/kg'), title('$\Delta$ residue', Interpreter='latex')
end
%% ========================================================================
if 0 % percentage change
    figure
    subplot(311), plot(Nstep_array/30/48,( KE-KE(1) )/ KE(1)*100 ), grid on
    ylabel('%'), title('$\Delta$KE/$\langle$KE$\rangle$', Interpreter='latex')
    
    subplot(312), plot(Nstep_array/30/48,(APE-APE(1))/APE(1)*100 ), grid on
    ylabel('%'), title('$\Delta$APE/$\langle$APE$\rangle$', Interpreter='latex')
    
    subplot(313), plot(Nstep_array/30/48,(BPE-BPE(1))/BPE(1)*100 ), grid on
    xlabel('Day'), ylabel('%'), title('$\Delta$BPE/$\langle$BPE$\rangle$', Interpreter='latex')
end
%% ========================================================================
if 1 % N^2 change
    figure
    for i=1:19:length(Nstep_array)
        plot(N2_z(i,:),zc), hold on, grid on
        ylabel('%'), title('$N^2(z)$', Interpreter='latex')
    end
    xlim(1e-6+[-1 1]*1e-8)
end
%% ========================================================================
if 1 % N^2 change
    figure, subplot(211)
    plot(Day_array(1:end),sqrt(mean(N2_z(1:end,:),2))), grid on
    xlabel('time (Day)'), ylabel('$\langle N\rangle_z$', Interpreter='latex')
    title('Corrected stratification')

    subplot(212)
    plot(Day_array(1:end),sqrt(mean(N2_star_z(1:end,:),2))), grid on
    xlabel('time (Day)'), ylabel('$\langle N^*\rangle_z$', Interpreter='latex')
    title('Rearranged stratification')
end
%% ========================================================================
% clear p_g p_Nf p_R0 Nx Ny Nz xc yc ZC CDF0 CDF1 i
% clear u v w b b0 b1 rho rho_1D rho_1D_sort rho_star rho_star_z N2_xyz
% clear APE_z BPE_z TPE_z
disp('Done!')
