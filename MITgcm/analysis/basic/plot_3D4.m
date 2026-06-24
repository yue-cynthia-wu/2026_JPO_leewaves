function plot_3D4(x,y,z,var,varName,varUnit,islice,cm,cl)    
    my_ylim=[-1800 0]; my_ytick=-2000:200:0; my_ytick_label=2000:-200:0;
    iPanel=1;
    %==================================================================
    %%                      Meridional section
    %==================================================================
    if (ndims(var)==2), var2d=var; %#ok<*ISMAT>
    else, var2d=squeeze(var(islice(1),:,:)); end
    % -----------------------------------------------------------------
    % Plot sections
    figure, if iPanel, subplot(1,8,1:7), end
    if contains(cm,'fill')
        pcolor(x/1e3,z,var2d'), hold on
        title(varName,'FontSize',20,'FontWeight','bold','Interpreter','latex')
    end    
    %------------------------------------------------------------------
    % Colormap
    if ~isnan(cl), clim(cl), end % call before colormap
    if ~contains(cm,'edge'), shading interp, end
    if contains(cm,'bluewhitered'), colormap(bluewhitered)
    elseif contains(cm,'jet'), colormap(jet)
    elseif contains(cm,'tempo'), cmocean('tempo')
    elseif contains(cm,'hot'), colormap(flipud(hot))
    elseif contains(cm,'self')
         cmself= interp1([0;1],[1 1 1; 1 0 1],linspace(0,1,256));
         colormap(cmself)
    end
    
    % Colorbar
    cbar=colorbar;
    if cl(1)<cl(2)<0, set(cbar,'XTick',[cl(1) 0 cl(2)]), else, set(cbar,'XTick',cl), end
    if strcmp(varName,'$\bar{u}$'), set(cbar,'YDir','reverse'); end
    if ~strcmp(varUnit,''), title(cbar,strcat('(',varUnit,')')), end 

    % Axis
    xlabel('y (km)'), xlim([y(1) y(end)]/1e3)
    ylabel('depth (m)')
    set(gca,'ylim',my_ylim,'ytick',my_ytick,'yticklabel',my_ytick_label,'TickDir','out')
    pbaspect([1,1,1])
    %----------------------------------------------------------------------
    % Plot horizontal mean        
    if iPanel
        subplot(1,8,8)
        plot(mean(var2d,1),z,'r'), grid on
        set(gca,'ylim',my_ylim,'ytick',my_ytick,'yticklabel',[],'TickDir','out')
%         xlabel(varUnit)
    end
    %==================================================================
    %%                         Zonal section
    %==================================================================
    if ndims(var)>2
        var2d=squeeze(var(:,islice(2),:));
        %------------------------------------------------------------------
        % Plot sections
        figure, if iPanel, subplot(1,8,1:7), end
        
        if contains(cm,'fill')
            pcolor(x/1e3,z,var2d'), hold on
            title(varName,'FontSize',20,'FontWeight','bold','Interpreter','latex')
        end
        %------------------------------------------------------------------
        % Colormap
        if ~isnan(cl), clim(cl), end % call before colormap
        if ~contains(cm,'edge'), shading interp, end
        if contains(cm,'bluewhitered'), colormap(bluewhitered)
        elseif contains(cm,'jet'), colormap(jet)
        elseif contains(cm,'tempo'), cmocean('tempo')
        elseif contains(cm,'hot'), colormap(flipud(hot))
        elseif contains(cm,'self')
             cmself= interp1([0;1],[1 1 1; 1 0 1],linspace(0,1,256));
             colormap(cmself)
        end    
        
        % Colorbar
        cbar=colorbar;
        if cl(1)<cl(2)<0, set(cbar,'XTick',[cl(1) 0 cl(2)]), else, set(cbar,'XTick',cl), end
        if ~strcmp(varUnit,''), title(cbar,strcat('(',varUnit,')')), end 

        % Axis
        xlabel('x (km)'), xlim([x(1) x(end)]/1e3)
        ylabel('depth (m)')
        set(gca,'ylim',my_ylim,'ytick',my_ytick,'yticklabel',my_ytick_label,'TickDir','out')
        pbaspect([1,1,1])
        %------------------------------------------------------------------
        % Plot horizontal mean        
        if iPanel
            subplot(1,8,8)
            plot(mean(var2d,1),z,'r'), grid on
            set(gca,'ylim',my_ylim,'ytick',my_ytick,'yticklabel',[],'TickDir','out')
            set(gca,'yticklabel',[],'TickDir','out')
%             xlabel(varUnit)
        end
    end % endif ndims(var)>2
end