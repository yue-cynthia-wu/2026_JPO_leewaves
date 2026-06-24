clear, close all
iPlot=1; iSave=1;

Nx=240; Ny=200; Nz=50;
dx=100; dy=100; dz=40;
gridx=dx/2:dx:Nx*dx-dx/2;
gridy=dy/2:dy:Ny*dy-dy/2;
Depth=-(Nz-1)*dz; gridz=0:-dz:Depth;

if 1
    fileID=fopen('BAT.bin','r','b');
    Q=fread(fileID,inf,'float32'); fclose(fileID);
    H=reshape(Q,[Nx,Ny]); H1d=mean(H(:,2:end-1),2); clear Q;
   
    if iPlot
        figure, subplot(211)
        mesh(gridx/1e3,gridy(2:end-1)/1e3,H(:,2:end-1)'); axis xy; colorbar
        xlabel('x (km)'), ylabel('y (km)'), title('Topography')        
        subplot(212), plot(gridx,H1d,'x-')
        xlabel('x (km)'), ylabel('z (m)')
        if iSave, saveas(gcf,'ini_topo.png'), end
    end
end

if 1
    fileID=fopen('U.bin','r','b');
    Q=fread(fileID,inf,'float32'); fclose(fileID);
    U=reshape(Q,[Nx,Ny,Nz]); clear Q
   
    if iPlot
        figure, pcolor(gridy/1e3,gridz,squeeze(U(Nx/2,:,:))'), shading interp, hold on
        contour(gridy/1e3,gridz,squeeze(U(Nx/2,:,:))',[1e-10 .01:.01:.2],'k'), colorbar
        xlabel('y (km)'), ylabel('z (m)'), title('U(y,z)')
        if iSave, saveas(gcf,'ini_U.png'), end
    end
end

if 0
    fileID=fopen('V.bin','r','b');
    Q=fread(fileID,inf,'float32'); fclose(fileID);
    V=reshape(Q,[Nx,Ny,Nz]); clear Q
   
    if iPlot
        figure, pcolor(gridy,gridz,squeeze(V(2,:,:))'), shading interp, hold on, colorbar
        xlabel('y (km)'), ylabel('z (m)'), title('V(y,z)')
        if iSave, saveas(gcf,'ini_V.png'), end
    end
end

if 1
    fileID=fopen('TEMP.bin','r','b');
    Q=fread(fileID,inf,'float32'); fclose(fileID);
    T=reshape(Q,[Nx,Ny,Nz]); clear Q
    
    if iPlot
        figure, pcolor(gridy/1e3,gridz,squeeze(T(2,:,:))'), shading interp, hold on
        contour(gridy/1e3,gridz,squeeze(T(2,:,:))',18.9:0.1:20,'k'), colorbar 
        xlabel('y (km)'), ylabel('z (m)'), title('Temperature')
        if iSave, saveas(gcf,'ini_Temp.png'), end
    end
end

if 0
    fileID=fopen('ViscAh.bin','r','b');
    Q=fread(fileID,inf,'float32'); fclose(fileID);
    Kh=reshape(Q,[Nx,Ny,Nz]); clear Q

    if iPlot
        figure, pcolor(gridx/1e3,gridy/1e3,squeeze(mean(Kh,3))'), shading interp, colorbar 
        xlabel('x (km)'), ylabel('y (km)'), title('Horizontal eddy viscosity')
        if iSave, saveas(gcf,'ini_visch.png'), end
    end
end

clear fileID ans