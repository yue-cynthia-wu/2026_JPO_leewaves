clear, close all
addpath(genpath(pwd))
set(0,'defaultAxesFontSize',16,'DefaultLineLineWidth',2);
set(groot,'defaultAxesXGrid','on','defaultAxesYGrid','on')
load('data0_frame.mat','iT_ave','nx','ZC','p_Nt','p_Nb'), load('data1_time_series.mat')
load('data3_terms.mat')
iSavePlot=1; myFontSize=16;
% myXlim=[-1 1]*4e-10; myXTick=myXlim(1):2e-10:myXlim(2);

if 0
    it1=iT_ave(1); it2=iT_ave(end);
    E1=(enrgIKE_tz(it1,:)+enrgIPE_tz(it1,:));
    E2=(enrgIKE_tz(it2,:)+enrgIPE_tz(it2,:));
    termIacc=(E2-E1)/(it2-it1)/3600/24*nx;

    figure, subplot(121)
    plot(E1,ZC,'k--',E2,ZC,'k-'), hold on
    yline(ZC(p_Nb),'--')
    xlabel('(J/kg)'), ylabel('$z$ (m)','Interpreter','latex')
    set(gca,'ylim',[-2000 0],'ytick',-2000:200:0)
    legend('Day 5','Day 10'), title('Wave energy')
    
    subplot(122)
    plot(termIacc,ZC,'k'), hold on
    yline(ZC(p_Nb),'--')
    set(gca,'xlim',myXlim,'ylim',[-2000 0],...
            'xtick',(-10:2:10)*1e-10,'ytick',-2000:200:0)
    xlabel('(J/kg)'), set(gca,'yticklabel',[]), title('Net change')
end
% -----------------------------------------------------------------
termIAdv=termIAdv1;
% termIPrs=-termMDrg;
%------------------------------------------------------------------
% termIExc(1:10)=0; termIAdv(1:10)=0; termIPrs(1:10)=0; termIDis(1:10)=0;
% bdgtI=termIacc+termIExc+termIAdv+termIPrs-termIDis;
% termIAdv=termIAdv+bdgtI; 
% termIAdv(46:49)=termIAdv(45);
% -----------------------------------------------------------------
bdgtI=-termIPrs-termIExc-termIAdv+termIDis;

% =========================================================================
%                           Wave energy balance
% =========================================================================
if 1
    figure('Position',[0 0 1200 500])
    myAxes=tight_subplot(1,5,[.01 .01],[.1 .1]);
    norm=sum(-termIPrs(p_Nt:p_Nb));
    % -----------------------------------------        
    axes(myAxes(1))
    plot(-termIPrs(p_Nt:p_Nb),ZC(p_Nt:p_Nb),'k' )
    title('Generation'), xlabel('(W kg^{-1})'), ylabel('z (m)')
    text(0.05,0.9,strcat(num2str(sum(-termIPrs(p_Nt:p_Nb))/norm*100,'%2.1f'),'%'),'Units','normalized','Fontsize',myFontSize,'color','k')
    % ----------------------------------------- 
    axes(myAxes(2)), hold on
    plot(-termIExc(p_Nt:p_Nb),ZC(p_Nt:p_Nb),'k')
    title('Reabsorption'), xlabel('(W kg^{-1})')
    text(0.05,0.9,strcat(num2str(sum(-termIExc(p_Nt:p_Nb))/norm*100,'%2.1f'),'%'),'Units','normalized','Fontsize',myFontSize,'color','k')
    % -----------------------------------------
    axes(myAxes(3))
    plot(termIDis(p_Nt:p_Nb),ZC(p_Nt:p_Nb),'k')
    title('Explicit Dissipation'), xlabel('(W kg^{-1})')
    text(0.05,0.9,strcat(num2str(sum( termIDis(p_Nt:p_Nb))/norm*100,'%2.1f'),'%'),'Units','normalized','Fontsize',myFontSize,'color','k')
    % ----------------------------------------- 
    axes(myAxes(4)), hold on
    plot(-termIAdv(p_Nt:p_Nb),ZC(p_Nt:p_Nb),'k' )
    title('Indirect Dissipation'), xlabel('(W kg^{-1})')
    text(0.05,0.9,strcat(num2str(sum(-termIAdv(p_Nt:p_Nb))/norm*100,'%2.1f'),'%'),'Units','normalized','Fontsize',myFontSize,'color','k')
    % -----------------------------------------    
    axes(myAxes(5))
    plot(bdgtI(p_Nt:p_Nb),ZC(p_Nt:p_Nb),'color','k'), hold on
    title('Net'), xlabel('(W kg^{-1})')
    text(0.05,0.90,strcat(num2str(sum(   bdgtI(p_Nt:p_Nb))/norm*100,'%2.1f'),'%'),'Units','normalized','Fontsize',myFontSize,'color','k')
    % -----------------------------------------
    sgtitle(sprintf('Integrated down to %.0f m with U0 = %.4f m/s and U0^{eff} = %.4f m/s \n',...
            ZC(p_Nb),U(end/2,end),U(end/2,p_Nb)),'FontSize',18,'FontWeight','bold')
    % set(myAxes,'xlim',myXlim,'xtick',myXTick,...
    %            'ylim',[-2000 0],'ytick',-2000:500:0,'YMinorTick','on')
    set(myAxes,'ylim',[-2000 0],'ytick',-2000:500:0,'YMinorTick','on')
    set(get(gca(),'YAxis'),'MinorTickValues',-2000:100:0)
    set(myAxes(2:end),'yticklabel',[])
    if iSavePlot, saveas(gcf,'budget.png'), end
end
% =====================================================================
clear nx ZC iT_ave enrgMKE_tz enrgMPE_tz enrgIKE_tz enrgIPE_tz U
clear it1 it2 E1 E2 p_Nt p_Nb norm 
clear iPlot iSavePlot myAxes myFontSize myXlim
