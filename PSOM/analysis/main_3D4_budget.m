clear, close all
set(groot,'defaultAxesXGrid','on'), set(groot,'defaultAxesYGrid','on')
set(0,'defaultAxesFontSize',18), set(0,'DefaultLineLineWidth',1.8);
addpath("./basics")
load("3D_data_frame.mat")
load("3D_data_terms.mat")
load('3D_data_velocity.mat','U')
myFontSize=16;

indz=20:256-6; 
zc_low=zc(indz(1)); zc_up=zc(indz(end));
U0=U(Ny/2,1); U0_eff=U(Ny/2,indz(1));

% =========================================================================
% termAdFF0=termAdFF0+termExLF; % remove the affect of ExLF on FF0
% termAdFF0=termAdFF0+termExMF;
% % Make exchange between lee- and free waves zero!
% termExSF=termExSF-termExLF; % remove the affect of ExLF on ExSF
% termExLF=0*zc; % remove ExLF
% =========================================================================
bdgtS= -termAdSS0...
       +termExSF...
       -termDrSF...
       -termPrS...
       +termReS_ke+termReS_pe...
       +termDiL0;

bdgtM= -termAdMM0...
       +termExML+termExMF...
       -termDrML-termDrMF...
       -termPrM...
       +termReS_ke+termReS_pe;

bdgtL= -termAdML-termAdLL0...
       -termExML+termExLF...
       -termDrLF...
       -termPrL...
       +termDiL0;
  
bdgtF= -termAdMF-termAdLF-termAdFF0...
       -termExMF-termExLF...
       -termPrF...
       +termReF_ke+termReF_pe...
       +termDiF0;

bdgtF= -termAdSF-termAdFF0...
       -termExSF...
       -termPrF...
       +termReF_ke+termReF_pe...
       +termDiF0;
%% ========================================================================  
if 0
    % =====================================================================
    %                             Net budgets
    % =====================================================================
    subplot(141)
    plot(bdgtS,zc,'b')
    ylim([-1925 0]), xlim([-1 1]*2e-10)
    title('Steady'), xlabel({'(W kg^{-1})'}), ylabel('z (m)')

    subplot(142)
    plot(bdgtM,zc,'b')
    ylim([-1925 0]), xlim([-1 1]*2e-10)
    title('Mean'), xlabel({'(W kg^{-1})'}), ylabel('z (m)')

    subplot(143)
    plot(bdgtL,zc,'r')
    ylim([-1925 0]), xlim([-1 1]*2e-10)
    title('Lee waves'), xlabel({'(W kg^{-1})'}), yticklabels([])
  
    subplot(144)
    plot(bdgtF,zc,'g')
    ylim([-1925 0]), xlim([-1 1]*2e-11)
    title('Free waves'), xlabel({'(W kg^{-1})'}), yticklabels([])
    
    sgtitle('Budget','Color','b','FontSize',20,'FontWeight','bold')
%     saveas(gcf,'Budget.eps','epsc')
end

%% ========================================================================  
if 0
    figure('Renderer','painters', 'Position',[0 1e4 1200 400])
    myAxes=tight_subplot(1,7,[.01 .01],[.1 .1]);
    myXRange=[-1 1]*6e-10;
    % =====================================================================
    %                          Steady energy balance
    % =====================================================================
    axes(myAxes(1))
    plot( termExSF,zc,'g'), ylabel('z (m)')
    title('Exchange')
    % ----------------------------------------- 
    axes(myAxes(2))
    plot(-termDrSF,zc,'g')
    title('Drag')
    % -----------------------------------------        
    axes(myAxes(3))
    plot(-termAdSS0,zc,'k',-termAdMM0-termAdLL0-termAdML-termDrML,zc,'m--')
    title('Advection')
    % -----------------------------------------           
    axes(myAxes(4))
    plot(-termPrS,zc,'k',-termPrM-termPrL,zc,'m--')
    title('Pressure-work')
    % -----------------------------------------        
    axes(myAxes(5))
    plot(termReS_ke,zc,'k', termReS_pe,zc,'k--')
    title('Restoration')
    % -----------------------------------------    
    axes(myAxes(6))
    plot(termDiL0,zc,'k' )
    title('Dissipation')
    % -----------------------------------------    
    axes(myAxes(7))
    plot(bdgtS,zc,'k')
    title('Net')
    % -----------------------------------------        
    yyaxis right, yticks([]), ylabel('Steady','Color','b','FontSize',30,'FontWeight','bold'), yyaxis left
    set(myAxes(1:7),'xlim',myXRange,'ylim',[zc_low 0],'yticklabel',1800:-200:0)
    set(myAxes(2:7),'yticklabel',[])
    saveas(gcf,'3D_budget_steady.eps','epsc')
end
%% ========================================================================  
if 1
    figure('Renderer','painters', 'Position',[0 1e4 1200 800])
    myAxes=tight_subplot(3,7,[.05 .01],[.06 .11],[.05 .04]);
    myXRange=[-1 1]*4.2e-10;
    norm=sum(-termPrL(indz));
    % =====================================================================
    %                          Mean energy balance
    % =====================================================================
    axes(myAxes(1)) 
    f1= termExML;
    f2= termExMF;
    plot( termExML,zc,'r-',  termExMF,zc,'g-')
    title('Exchange'), ylabel('z (m)')
    text(0.05,0.9,strcat(num2str(sum(f1(indz))/norm*100,'%+2.1f'),'%'),'Units','normalized','Fontsize',myFontSize,'color','r')
    text(0.05,0.8,strcat(num2str(sum(f2(indz))/norm*100,'%+2.1f'),'%'),'Units','normalized','Fontsize',myFontSize,'color','g')
    % ----------------------------------------- 
    axes(myAxes(2))
    f1=-termDrML;
    f2=-termDrMF;
    plot(-termDrML,zc,'r-', -termDrMF,zc,'g-')
    title('Drag')
    text(0.05,0.9,strcat(num2str(sum(f1(indz))/norm*100,'%+2.1f'),'%'),'Units','normalized','Fontsize',myFontSize,'color','r')
    text(0.05,0.8,strcat(num2str(sum(f2(indz))/norm*100,'%+2.1f'),'%'),'Units','normalized','Fontsize',myFontSize,'color','g')
    % -----------------------------------------        
    axes(myAxes(3))
    f=-termAdMM0;
    plot(f,zc,'b-')
    title('Advection')
    text(0.05,0.9,strcat(num2str(sum(f(indz))/norm*100,'%+2.1f'),'%'),'Units','normalized','Fontsize',myFontSize)
    % -----------------------------------------           
    axes(myAxes(4))
    f=-termPrM;
    plot(f,zc,'k-')
    title('Pressure-work')
    text(0.05,0.9,strcat(num2str(sum(f(indz))/norm*100,'%+2.1f'),'%'),'Units','normalized','Fontsize',myFontSize)
    % -----------------------------------------        
    axes(myAxes(5))
    f=termReS_ke+termReS_pe;
    plot(termReS_ke,zc,'k-', termReS_pe,zc,'k--')
    title('Restoration')
    text(0.05,0.9,strcat(num2str(sum(f(indz))/norm*100,'%+2.1f'),'%'),'Units','normalized','Fontsize',myFontSize)
    % -----------------------------------------    
    axes(myAxes(6))
    f=zc*0;
    plot(f,zc,'k-' )
    title('Dissipation')
    text(0.05,0.9,strcat(num2str(sum(f(indz))/norm*100,'%+2.1f'),'%'),'Units','normalized','Fontsize',myFontSize)
    % -----------------------------------------    
    axes(myAxes(7))
    f=bdgtM;
    plot(f,zc,'k-')
    title('Net')
    text(0.05,0.9,strcat(num2str(sum(f(indz))/norm*100,'%+2.1f'),'%'),'Units','normalized','Fontsize',myFontSize)
    
    yyaxis right, yticks([]), ylabel('Mean','Color','b','FontSize',30,'FontWeight','bold'), yyaxis left
    
    % =====================================================================
    %                           Lee-wave energy balance
    % =====================================================================    
    axes(myAxes(7+1))
    f1=-termExML;
    f2= termExLF;
    plot(-termExML,zc,'b-',  termExLF,zc,'g-')
    ylabel('z (m)')
    text(0.05,0.9,strcat(num2str(sum(f1(indz))/norm*100,'%+2.1f'),'%'),'Units','normalized','Fontsize',myFontSize,'color','b')
    text(0.05,0.8,strcat(num2str(sum(f2(indz))/norm*100,'%+2.1f'),'%'),'Units','normalized','Fontsize',myFontSize,'color','g')
    % -----------------------------------------    
    axes(myAxes(7+2))
    f=-termDrLF;
    plot(f,zc,'g-')
    text(0.05,0.9,strcat(num2str(sum(f(indz))/norm*100,'%+2.1f'),'%'),'Units','normalized','Fontsize',myFontSize)
    % -----------------------------------------
    axes(myAxes(7+3))
    f1=-termAdML;
    f2=-termAdLL0;
    plot(-termAdML,zc,'b-', -termAdLL0,zc,'r-')
    text(0.05,0.9,strcat(num2str(sum(f1(indz))/norm*100,'%+2.1f'),'%'),'Units','normalized','Fontsize',myFontSize,'color','b')
    text(0.05,0.8,strcat(num2str(sum(f2(indz))/norm*100,'%+2.1f'),'%'),'Units','normalized','Fontsize',myFontSize,'color','r')
    % -----------------------------------------
    axes(myAxes(7+4))
    f=-termPrL;
    plot(f,zc,'k-' )
    text(0.05,0.9,strcat(num2str(sum(f(indz))/norm*100,'%+2.1f'),'%'),'Units','normalized','Fontsize',myFontSize)
    % -----------------------------------------    
    axes(myAxes(7+5))
    f=zc*0;
    plot(f,zc,'k-' )
    text(0.05,0.9,strcat(num2str(sum(f(indz))/norm*100,'%+2.1f'),'%'),'Units','normalized','Fontsize',myFontSize)
    % -----------------------------------------    
    axes(myAxes(7+6))
    f=termDiL0;
    plot(f,zc,'k-' )
    text(0.05,0.9,strcat(num2str(sum(f(indz))/norm*100,'%+2.1f'),'%'),'Units','normalized','Fontsize',myFontSize)
    % -----------------------------------------    
    axes(myAxes(7+7))
    f=bdgtL;
    plot(f,zc,'k-')
    text(0.05,0.9,strcat(num2str(sum(f(indz))/norm*100,'%+2.1f'),'%'),'Units','normalized','Fontsize',myFontSize)

    yyaxis right, yticks([]), ylabel('Lee waves','Color','r','FontSize',30,'FontWeight','bold'), yyaxis left

    % =====================================================================
    %                          Free-wave energy balance
    % =====================================================================
    axes(myAxes(14+1))
    f1=-termExMF;
    f2=-termExLF;
    plot(-termExMF,zc,'b-', -termExLF,zc,'r-')
    xlabel('(W kg^{-1})'), ylabel('z (m)')
    text(0.05,0.9,strcat(num2str(sum(f1(indz))/norm*100,'%+2.1f'),'%'),'Units','normalized','Fontsize',myFontSize,'color','b')
    text(0.05,0.8,strcat(num2str(sum(f2(indz))/norm*100,'%+2.1f'),'%'),'Units','normalized','Fontsize',myFontSize,'color','r')
    % -----------------------------------------
    axes(myAxes(14+2))
    xlabel('(W kg^{-1})')
    % -----------------------------------------    
    axes(myAxes(14+3))
    f1=-termAdMF;
    f2=-termAdLF;
    f3=-termAdFF0;
    plot(-termAdMF,zc,'b-',-termAdLF,zc,'r-',-termAdFF0,zc,'g-')
    xlabel('(W kg^{-1})')
    text(0.05,0.9,strcat(num2str(sum(f1(indz))/norm*100,'%+2.1f'),'%'),'Units','normalized','Fontsize',myFontSize,'color','b')
    text(0.05,0.8,strcat(num2str(sum(f2(indz))/norm*100,'%+2.1f'),'%'),'Units','normalized','Fontsize',myFontSize,'color','r')
    text(0.05,0.7,strcat(num2str(sum(f3(indz))/norm*100,'%+2.1f'),'%'),'Units','normalized','Fontsize',myFontSize,'color','g')
    % ----------------------------------------- 
    axes(myAxes(14+4))
    f=-termPrF;
    plot(f,zc,'k-')
    xlabel('(W kg^{-1})')
    text(0.05,0.9,strcat(num2str(sum(f(indz))/norm*100,'%+2.1f'),'%'),'Units','normalized','Fontsize',myFontSize)
    % -----------------------------------------
    axes(myAxes(14+5))
    f=termReF_ke+termReF_pe;
    plot(termReF_ke,zc,'k-',termReF_pe,zc,'k--')
    xlabel('(W kg^{-1})')
    text(0.05,0.9,strcat(num2str(sum(f(indz))/norm*100,'%+2.1f'),'%'),'Units','normalized','Fontsize',myFontSize)
    % -----------------------------------------
    axes(myAxes(14+6))
    f=termDiF0;
    plot(f,zc,'k-')
    xlabel('(W kg^{-1})')
    text(0.05,0.9,strcat(num2str(sum(f(indz))/norm*100,'%+2.1f'),'%'),'Units','normalized','Fontsize',myFontSize)
    % -----------------------------------------
    axes(myAxes(14+7))
    f=bdgtF;
    plot(f,zc,'k')
    xlabel('(W kg^{-1})')
    text(0.05,0.9,strcat(num2str(sum(f(indz))/norm*100,'%+2.1f'),'%'),'Units','normalized','Fontsize',myFontSize)

    yyaxis right, yticks([]), ylabel('Free waves','Color','g','FontSize',30,'FontWeight','bold'), yyaxis left
    % -----------------------------------------
    % Repeat axis settings
    set(myAxes,'xlim',myXRange,         'xtick',(-4:2:4)*1e-10,...
               'ylim',[zc_low zc_up], 'ytick',[zc_low,-1500:500:-500,zc_up], 'yticklabel',[zc_low,-1500:500:-500,0])
    set(myAxes(15:21),'xlim',myXRange,'xtick',(-4:2:4)*1e-10)
    set(myAxes([2:7,9:14,16:21]),'yticklabel',[])  
    sgtitle(sprintf('Near-bottom flow speeds: |U_0| = %.3f m/s and |U_0^{eff}| = %.3f m/s', U0, U0_eff),'Fontsize',myFontSize+4);
    saveas(gcf,'3D_budget.png')
end

%% ------------------------------------------------------------------------
%     termID=-termIDkeh_z-termIDkev_z-termIDbh_z -termIDbv_z;
%     termEX= termIEuy_z +termIEuz_z +termIEvy_z +termIEvz_z +termIEwy_z +termIEwz_z +termIEby_z +termIEbz_z;
%     termWW= termITke_z +termITpe_z;
%     Nf=15+2+3;
%     
%     ratioID =sum(termID(1+Nf:end))    /sum(-termIPz_z(1+Nf:end));
%     ratioEX =sum(termEX(1+Nf:end))    /sum(-termIPz_z(1+Nf:end));
%     ratioWW =sum(termWW(1+Nf:end))    /sum(-termIPz_z(1+Nf:end));
%     ratioNet=sum(termIRHS_z(1+Nf:end))/sum(-termIPz_z(1+Nf:end));
% 
%     fprintf('Dissipative ratio: %.2f%% \n',           100*ratioID );
%     fprintf('Reabsorptive ratio: %.2f%% \n',          100*ratioEX );
%     fprintf('Wave-wave interactive ratio: %.2f%% \n', 100*ratioWW );
%     fprintf('Net ratio: %.2f%% \n',                   100*ratioNet);
%     fprintf('Total ratio: %2.f \n',ratioID+ratioEX+ratioWW+ratioNet);

%     termIRHS=mean(termIRHS_z(1+Nf:end))
%     termMRHS=mean(termMRHS_z(1+Nf:end))
%     termTRHS=mean(termTRHS_z(1+Nf:end))
%   
% clear termID  termEX  termWW
% clear ratioID ratioEX ratioWW ratioNet

clear indz f f1 f2 f3 norm
clear Jac rho_star N2_xyz N2_yz Nstep_array Nt Nx Ny Nz xc yc ZC zd % in '3D_data_frame.mat'
clear myAxes myXRange myFontSize

disp('Done!')