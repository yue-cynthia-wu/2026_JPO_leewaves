close all
iPlot='ener'; iSavePlot=0;
% =========================================================================
%%                 3D fields, slices in (x,z) & (y,z) 
% =========================================================================
if 0
    cl=NaN; ct=0; %#ok<*NASGU>
    islice=[Nx/2,Ny/2];
    % ----------------------------------------------------
    % % Model outputs:
    var=U;   varName='$\bar{u}$';    cm='fill_bluewhitered_contour';  ct=0.01:0.02:0.18; cl=[0 .18]; varUnit='m/s';
%     var=u1;       varName='$u''$';  cm='fill_bluewhitered';  cl=[-1 1]*2e-2; varUnit='m/s';
%     var=V;        varName='$\bar{v}_a$';  cm='fill_bluewhitered_isopycnal';  cl=[-1 1]*2e-3; varUnit='m/s';
%     var=v1;       varName='$v''$';  cm='fill_bluewhitered';  cl=[-1 1]*2e-2; varUnit='m/s';
%     var=W;        varName='$\bar{w}_a$';  cm='fill_bluewhitered_isopycnal';  cl=[-1 1]*6e-4; 
%     var=w1;       varName='$w''$';  cm='fill_bluewhitered';  cl=[-1 1]*4e-3;
%     var=B;             varName='$\bar{b}$';       cm='fill_bluewhitered'; cl=[-1 1]*2e-3; 
%     var=b1;            varName='$b_1$';      cm='fill_bluewhitered';  cl=[-1 1]*2e-5;
%     var=rho-p_R0;      varName='$\rho$';  cm='fill_contour_tempo'; cl=[0 .2]; ct=0:0.005:0.3;
    % var=rho_star-p_R0; varName='rhostar'; cm='fill_contour_tempo'; cl=[0 0.3];
    % ----------------------------------------------------
    % % Dissipation rate:
%     var=log10(termTDRke_xyz); varName='log10$(\epsilon)$'; cm='fill_hot'; cl=[-12 -8]; %cl=[-12.5 -7.5];
%     fprintf('Max. dissipation rate at Day %2d %02d:%02d:%02d is %1.4f \n', time,max(max(max(var))) )
    % ----------------------------------------------------
    % % Gradient Fr:
    if 0
        islice=[Nx/2-5,Ny/2+1];
        [dudz,dvdz,drdz]=deal(nan(size(u)));
        for i=1:Nx
        for j=1:Ny
            zc1D=squeeze(ZC(i,j,:))'; % is different from zc which is average
            dudz(i,j,:)=diffxy(zc1D,squeeze(u(i,j,:)),1,1); 
            dvdz(i,j,:)=diffxy(zc1D,squeeze(v(i,j,:)),1,1); 
            drdz(i,j,:)=diffxy(zc1D,squeeze(rho(i,j,:)),1,1);
        end
        end
        n_xyz=sqrt(-p_g*drdz./rho); gFr=sqrt(dudz.^2+dvdz.^2)./n_xyz;
        ind=find(drdz>=0); 
        if ~isempty(ind)
            fprintf('Buoyancy instability found in %d grids! \n',length(ind))
            n_xyz(ind)=nan; gFr(ind)=nan;
        end
        % var=n_xyz; varName='N';  cm='fill_jet_contour'; cl=[6 13]*1e-4;
        var=gFr; varName='Fr';  cm='fill_bluewhitered'; cl=[0 1.3]; ct=[1 2];
        fprintf('Max. gradient Fr at Day %2d %02d:%02d:%02d is %1.4f \n', time,max(max(max(var))) )
    end
    clear i j zc1D dudz dvdz drdz ind
    % ----------------------------------------------------
    plot_3D4(xc,yc,zc,var,varName,varUnit,islice,cm,cl)
    clear var varName varUnit islice cm cl ct
end
% =========================================================================
%%                      Mean and wave energies
% =========================================================================
if 0
    figure%('Renderer','painters', 'Position',[10 10 600 600])
    subplot(131), myLegend={}; hold on, grid on
%     subplot(121), myLegend={}; hold on, grid on
    plot(termMKE_z,zc,'k')
%     plot(termMPE_z,zc,'k--')
    xlabel('(J kg^{-1})'), ylabel('z (m)'), title('Mean')
    xlim([0 1]*1e-3), ylim([zc(end) 0])
    legend(myLegend)
    %----------------------------------
    subplot(132), myLegend={}; hold on, grid on
%     subplot(122), myLegend={}; hold on, grid on
    plot(termIKE_z,zc,'k-' ), myLegend{end+1}='KE';
%     plot(termIPE_z,zc,'k--'), myLegend{end+1}='APE';
    xlabel('(J kg^{-1})'), title('Wave')
    xlim([0 1]*1e-4), ylim([zc(end) 0]), yticklabels([])
    legend(myLegend)
    %----------------------------------
    subplot(133), myLegend={}; hold on, grid on
    plot(termTKE_z,zc,'k'), myLegend{end+1}='Total KE';
    plot(termMKE_z+termIKE_z,zc,'m--'), myLegend{end+1}='Mean+wave KE';
%     plot(termTPE_z,zc,'k'), myLegend{end+1}='Total APE';
%     plot(termMPE_z+termIPE_z,zc,'m--'), myLegend{end+1}='Mean+wave APE';
    xlabel('(J kg^{-1})'), ylabel('z (m)'), title('Total')
    xlim([0 1]*1e-3), ylim([zc(end) 0]), yticklabels([])
    legend(myLegend)
    %----------------------------------
    % timestamp=annotation('textbox',[.78 .925 .23 .055],...
    %       'String',sprintf('@ Day %02d %02d:%02d:%02d',time),...
    %       'Color','r','FontSize',my_fontsize_timestamp,'EdgeColor','k');
    sgtitle('Energy partition','Color','b','FontSize',20,'FontWeight','bold')
    if iSavePlot, saveas(gcf,'3D_energies_z.eps','epsc'), end
end

if 1
plot(termExke_z,zc)

end
