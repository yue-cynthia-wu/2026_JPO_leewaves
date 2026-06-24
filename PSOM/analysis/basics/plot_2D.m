function plot_2D(x,y,var,varName,dt,it_plot,iDir,p_Nf,zd,cm,ct,varargin)

    % xc|yc has size (Nx,1)|(Ny,1), replicate to (Nx,Nz)|(Ny,Nz) 
    y_plot=y(:,1+p_Nf:end);
    x_plot=repmat(x,1,length(y_plot(1,:)));
    if strcmp(iDir,'along'), zd=(zd+2000)*10-2000; end
       
    % Set up axis
    if strcmp(iDir,'along')
        title(strcat(varName,'(x,z)')); xlabel('x (km)')
    else
        title(strcat(varName,'(y,z)')); xlabel('y (km)')
    end
    
    ylabel('z (m)'), xlim([0 max(x)]), ylim([-2050 0])
    set(gca,'NextPlot','replacechildren'); % don't override axis
    
    if strcmp(iDir,'along')
        varName=strcat(varName,'_xz'); xlabel('x (km)')
    else
        varName=strcat(varName,'_yz'); xlabel('y (km)')
    end
    
    % Create video
    if length(it_plot)>1 
        video=VideoWriter(strcat('2D_',varName),'MPEG-4');
        video.FrameRate=12; open(video);
    end  

    for i=1:length(it_plot)    
        it=it_plot(i);
        var_plot=squeeze(var(:,1+p_Nf:end,it));

        % Plot
        if contains(cm,'fill')
            pcolor(x_plot,y_plot,var_plot); shading interp, hold on
        end          
        if contains(cm,'contour')
            contour(x_plot,y_plot,var_plot,ct,...
                   'ShowText','off','LineWidth',1,'LineColor',[.5 .5 .5])
        end
        plot(x,zd,'g:','LineWidth',3)
        
        % Plot horizontal mean
        var_mean=mean(var_plot,1);
        y_mean  =mean(y_plot,  1);
        plot(var_mean*1e10+2.5,y_mean) % EF
%         plot(var_mean*1e3+1,y_mean) % w
        % plot(var_mean*1e1+1,y_mean) % u
        
        % Timestamp
        timeDay=floor((it-1)*dt/3600/24); timeRes=(it-1)*dt-timeDay*24*3600;
        timeHr =floor(timeRes/3600);  timeRes=timeRes-timeHr*3600;
        timeMin=floor(timeRes/60);    timeSec=timeRes-timeMin*60;
        time=[timeDay timeHr timeMin timeSec];
        timestamp=annotation('textbox',[.574 .928 .26 .06],...
                  'String',sprintf('@ Day %02d %02d:%02d:%02d',time),...
                  'Color','r','FontSize',16,'EdgeColor','k');
        
        % Colorbar limit
        if ~isempty(varargin)
            cl=cell2mat(varargin(1)); set(gca,'clim',cl); 
        end
        
        % Colormap (must after colorbar limit)
        if contains(cm,'bluewhitered'), colormap(bluewhitered)
        elseif contains(cm,'jet'), colormap(jet)
        elseif contains(cm,'tempo'), cmocean('tempo')
        end
        
        colorbar

        %% Save plot
        if length(it_plot)==1 % Save EPS
            saveas(gcf,strcat('2D_',varName,'.eps'),'epsc')
        else % Save MP4
            frame=getframe(gcf); writeVideo(video,frame); 
            delete(timestamp), cla % clear plot but keep axis
        end
    end
end