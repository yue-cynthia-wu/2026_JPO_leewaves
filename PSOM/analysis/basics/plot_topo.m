function [dx, k_dominant, l_dominant] = plot_topo(xc,ZC,Nx,f,n,Umax,iPlot)
    %% Bottom topography
    dx = xc(2)-xc(1); % x-grid spacing (km)
    fx = (ZC(:,1,1)+ZC(:,1,2))/2; % take the bottom topography as a function of x (km)
    fx = fx - mean(fx); % move the mean to zero
    amplitude = max(abs(fx));

    [k, fk] = my_fft(fx,dx,Nx); % fk = fft(fx), call myfft.m
    [~,indMax] = max(fk); % find the index for max. fk
    k_dominant = k(indMax(1)); % obtain the dominant k
    l_dominant = 4800;
    k_dominant = 2*pi/l_dominant;
    
    %% Approximated
    fx0 = amplitude * sin(-2*pi/4.8e3*xc); % approximated topography
    [k0,fk0] = my_fft(fx0,dx,Nx);
   
    if iPlot
        figure, subplot(211)
        plot(xc/1e3,fx), hold on, grid on
        plot(xc/1e3,fx0,'--')%, legend('periodic','approximated')
        xlabel('x (km)'), ylabel('z (m)'), title('Spatial domain')
        xlim([0 (xc(end)-dx/2)/1e3])
        
        subplot(212)
        plot(k,fk), hold on, grid on
        plot(k0,fk0,'--'), legend('periodic','approximated','Location','NorthWest')  
%         vline(k_dominant,'g--')
        xlabel('k (1/m)'), ylabel('z (m)'), title('Wavenumber domain')
        xlim([0 3e-3])
        
        subplot(212)
        annotation('textbox',[.5 .5 .3 .3],'String',...
            sprintf( 'Dominant wavenumber %.2e m^{-1} \n Dominant wavelength %1.2f km \nf=%.2e < kU=%.2e < 2f=%.2e (rad/m)',...
                     [k_dominant, l_dominant/1e3,...
                      f, k_dominant*Umax, 2*f] ),'FitBoxToText','on')
    end
end