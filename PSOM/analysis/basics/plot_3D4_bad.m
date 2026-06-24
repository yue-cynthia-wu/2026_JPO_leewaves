function plot_3D3(x,y,Z,zd,varp,varm,varName,varUnit,rho,islice,Nstep,time,cm,cl,ct,cbar_ticks,iFormat)
    [~,~,Nz]=size(Z); Nstep_start=10080;
    my_ylim=[-2025 0]; my_ytick=-2000:200:0; my_ytick_label=2000:-200:0;
  
    % Set panels
%     ip=1;
%     if ndims(var)>2 % two columns
% %             if Nstep==Nstep_start %&& strcmp(iFormat,'GIF')
%             figure('Renderer','painters', 'Position',[10 10 560*1.6 420])
% %             end
%         tile=tiledlayout(1,2,'TileSpacing','tight'); %#ok<*NASGU>
%     else
%         if Nstep==Nstep_start %&& strcmp(iFormat,'GIF')
%             figure('Renderer','painters', 'Position',[10 10 560*1 420])
%         end
%         tile=tiledlayout(1,1,'TileSpacing','tight');
%     end
    
    %==================================================================
    %%                      Meridional section
    %==================================================================
    % y has size (Ny,1), replicate to (Ny,Nz)
    % Z,var have size (Nx,Ny,Nz), squeeze to (Ny,Nz)
    X    =repmat(y,1,Nz);
    Z2d  =squeeze(Z(islice(1),:,:)); 
    if (ndims(varp)==2), var2dp=varp; %#ok<*ISMAT>
    else, var2dp=squeeze(varp(islice(1),:,:)); end
    if (ndims(varm)==2), var2dm=varm; %#ok<*ISMAT>
    else, var2dm=squeeze(varm(islice(1),:,:)); end
    
    % -----------------------------------------------------------------
    % Plot sections
    figure
%     nexttile([ip ip])
    if contains(cm,'fill')
        axp = axes;
        pcolor(axp,X/1e3,Z2d,var2dp); hold on, shading interp
        axm = axes;
        pcolor(axm,X/1e3,Z2d,var2dm); hold on, shading interp
        linkaxes([axp,axm])
    end

    if contains(cm,'contour')
        [c,h]=contour(X/1e3,Z2d,var2d,ct,'ShowText','On',...
                      'LineWidth',1,'LineColor',[.5 .5 .5]); %#ok<*ASGLU>
        % h.LevelList=round(h.LevelList,3); 
        clabel(c,h,'FontSize',14,'Color','k')      
    end

    % Plot isopycnals
    if contains(cm,'isopycnal')
        rho2d=squeeze(rho(islice(1),:,:));
        [c,h]=contour(X/1e3,Z2d,rho2d,0:.02:.26,'ShowText','off',...
                      'LineWidth',.5,'LineColor',[.5 .5 .5]); %#ok<*ASGLU>
                  disp('isopycnal')
    end       

    % Plot topography
    plot(X(:,1)/1e3,zd(islice(1))*ones(size(X(:,1))),'g:','LineWidth',5)

    % Plot vertical line 
    if strcmp(varName,'Fr')
        myLine=xline(y(islice(2))/1e3);
        set(myLine,'LineStyle',':','Linewidth',2,'Color','k')
    end

    % Colormap and colorbar
    if ~isnan(cl), clim(cl), end % call before colormap
    if ~contains(cm,'edge'), shading interp, end
    if contains(cm,'bluewhitered'), colormap(bluewhitered)
    elseif contains(cm,'log')
        n=2; mapp=[1 1 1; .5 0 0];
        mapp=interp1(1:n,mapp,linspace(1,n,20));
        n=2; mapm=[1 1 1; 0 0 .5];
        mapm=interp1(1:n,mapm,linspace(1,n,20));
        colormap(axp,mapp), colormap(axm,mapm)
    elseif contains(cm,'jet'), colormap('jet')
    elseif contains(cm,'tempo'), cmocean('tempo')
    elseif contains(cm,'self')
         cmself= interp1([0;1],[1 1 1; 1 0 1],linspace(0,1,256));
         colormap(cmself)
    end

    cbar=colorbar; if ~isnan(cbar_ticks), set(cbar,'XTick',cbar_ticks), end
    if strcmp(varName,'$\bar{u}$'), set(cbar,'YDir','reverse'); end
    if ~strcmp(varUnit,''), title(cbar,strcat('(',varUnit,')')), end 

    % Axis
    xlabel('y (km)'), xlim([y(1) y(end)]/1e3)
    set(gca,'ylim',my_ylim,'ytick',my_ytick,'yticklabel',[],'TickDir','out')
    ylabel('depth (m)')
    set(gca,'ylim',my_ylim,'ytick',my_ytick,'yticklabel',my_ytick_label,'TickDir','out')
    pbaspect([1,1,1])
    
    if strcmp(varName,'Fr')
        title([varName,' at $x =$ ',num2str(x(islice(1))/1e3),' (km)'],...
              'FontSize',20,'FontWeight','bold','Interpreter','latex')
    else
        title(varName,'FontSize',20,'FontWeight','bold','Interpreter','latex')
    end

    %==================================================================
    %%                         Zonal section
    %==================================================================
    if ndims(varp)>2
        x=[x; x+1200; x+1200*2; x+1200*3];
        X    =repmat(x,1,Nz); % x has size (Nx,1), replicate to (Nx,Nz)
        Z2d  =squeeze(Z(:,islice(2),:)); % Z,var have size (Nx,Ny,Nz), squeeze to (Nx,Nz)
        var2dp=squeeze(varp(:,islice(2),:));
        var2dm=squeeze(varm(:,islice(2),:));

        Z2d=[Z2d; Z2d; Z2d; Z2d];
        var2dp=[var2dp; var2dp; var2dp; var2dp];
        var2dm=[var2dm; var2dm; var2dm; var2dm];
        zd=[zd; zd; zd; zd];
        %--------------------------------------------------------------
        % Plot sections
        figure
%         nexttile([ip ip]), pbaspect([1,1,1])
        if contains(cm,'fill')
            axp = axes;
            pcolor(axp,X/1e3,Z2d,var2dp); hold on, shading interp
            axm = axes;
            pcolor(axm,X/1e3,Z2d,var2dm); hold on, shading interp
            linkaxes([axp,axm])
        end

        if contains(cm,'contour')
            [c,h]=contour(X/1e3,Z2d,var2d,ct,'ShowText','On',...
                          'LineWidth',1,'LineColor',[.5 .5 .5]);
            % h.LevelList=round(h.LevelList,3); 
            clabel(c,h,'FontSize',14,'Color','k')      
        end

        % Plot topography
        plot(X(:,1)/1e3,(zd+2000)*5-2000,'g:','LineWidth',5)

%         % Plot vertical line
%         if strcmp(varName,'Fr')
%             myLine=xline(x(islice(1))/1e3);
%             set(myLine,'LineStyle',':','Linewidth',2,'Color','k')
%         end

        % Colormap and colorbar
        if ~isnan(cl), clim(cl), end % call before colormap
        if ~contains(cm,'edge'), shading interp, end
        if contains(cm,'bluewhitered'), colormap(bluewhitered)
        elseif contains(cm,'log')
            n=2; mapp=[1 1 1; .5 0 0];
            mapp=interp1(1:n,mapp,linspace(1,n,20));
            n=2; mapm=[1 1 1; 0 0 .5];
            mapm=interp1(1:n,mapm,linspace(1,n,20));
            colormap(axp,mapp), colormap(axm,mapm)
        elseif contains(cm,'jet'), colormap('jet')
        elseif contains(cm,'tempo'), cmocean('tempo')
        elseif contains(cm,'self')
             cmself= interp1([0;1],[1 1 1; 1 0 1],linspace(0,1,256));
             colormap(cmself)
        end    
        
        cbar=colorbar; if ~isnan(cbar_ticks), set(cbar,'XTick',cbar_ticks), end
        % cbar.Layout.Tile='east';
        if ~strcmp(varUnit,''), title(cbar,strcat('(',varUnit,')')), end 

        % Axis
        xlabel('x (km)'), xlim([x(1) x(end)]/1e3)
        ylabel('depth (m)')
        set(gca,'ylim',my_ylim,'ytick',my_ytick,'yticklabel',my_ytick_label,'TickDir','out')
        pbaspect([1,1,1])
        
        if strcmp(varName,'Fr')
            title([varName,' at $y = 0$'],...
                  'FontSize',20,'FontWeight','bold','Interpreter','latex')              
        else
            title(varName,'FontSize',20,'FontWeight','bold','Interpreter','latex')
        end
        
        %--------------------------------------------------------------
        % Plot horizontal mean
%             plot(mean(var2d,1),mean(Z2d,1)), grid on
%             set(gca,'ylim',my_ylim,'ytick',my_ytick,'yticklabel',[],'TickDir','out')
        %--------------------------------------------------------------        
    end % endif ndims(var)>2
            
    %% =====================================================================
    % Annotation
    if strcmp(iFormat,'GIF')
        if ndims(var)>2
            timestamp=annotation('textbox',[.5-.145/2 .925 .145 .055],...
                  'String',sprintf('@ Day %02d %02d:%02d:%02d',time),...
                  'Color','r','FontSize',14,'EdgeColor','k');        
        else
            timestamp=annotation('textbox',[.597 .925 .23 .055],...
                  'String',sprintf('@ Day %02d %02d:%02d:%02d',time),...
                  'Color','r','FontSize',14,'EdgeColor','k');
        end
    end
    
%     % Save files
%     if strcmp(varName(1),'\') || strcmp(varName(1),'$')
%         varName=varName(2:end);
%     end
%     
%     if strcmp(varName(1),'\') || strcmp(varName(1),'$')
%         varName=varName(2:end);
%     end
%     
%     if strcmp(varName(end),'\') || strcmp(varName(end),'$')
%         varName=varName(1:end-1);
%     end
%     
%     if strcmp(iFormat,'GIF') % Save as .GIF
%         frame=getframe(gcf); im=frame2im(frame); [imind,cm2]=rgb2ind(im,256); 
%         if Nstep==Nstep_start
%             imwrite(imind,cm2,strcat('3D_var_',varName,'.gif'),'gif','Loopcount',1); 
%         else
%             imwrite(imind,cm2,strcat('3D_var_',varName,'.gif'),'gif','WriteMode','append'); 
%         end
%         delete(timestamp)
%     end
%     
%     if strcmp(iFormat,'EPS') % Save as .PNG
%         saveas(gcf,strcat('3D_var_',varName,'.eps'),'epsc')
% %         saveas(gcf,strcat('3D_var_',varName,'.fig'))
%         % saveas(gcf,strcat('3D_',varName,sprintf('_%05d',Nstep),'.eps'),'epsc')
%     end
end