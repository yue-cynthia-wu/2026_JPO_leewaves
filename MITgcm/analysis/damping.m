clear, clc
dx=100; dz=8;

disp('Original damping timescale:')
Bh=125;  TBh=(Bh*(2/dx)^4)^(-1)/3600;
Av=4e-3; TAv=(Av*(2/dz)^2)^(-1)/3600;
fprintf('    Biharmonic horizontal damping %.2e, timescale = %.4f hours\n', Bh,TBh)
fprintf('    Laplacian vertical damping %.2e, timescale = %.4f hours\n', Av,TAv)

% -------------------------------------------------------------------------
% disp('Match damping timescale:')
% Bv=Av*dz^2/4; TBv=(Bv*(2/dz)^4)^(-1)/3600/24;
% Ah=4*Bh/dx^2; TAh=(Ah*(2/dx)^2)^(-1)/3600/24;
% fprintf('    Biharmonic vertical damping %.2e, timescale = %.4f day\n', Bv,TBv)
% fprintf('    Laplacian horizontal damping %.2e, timescale = %.4f day\n', Ah,TAh)

% -------------------------------------------------------------------------
disp('New damping timescale:')
dx=100; dz=40;
Ah=.05;   TAh=(Ah*(2/dx)^2)^(-1)/3600;
% Bh=125; TBh=(Bh*(2/dx)^4)^(-1)/3600;
Av=.1;  TAv=(Av*(2/dz)^2)^(-1)/3600;
fprintf('    Laplacian horizontal damping %.2e, timescale = %.4f hours\n', Ah,TAh)
% fprintf('    Biharmonic horizontal damping %.2e, timescale = %.4f hours\n', Bh,TBh)
fprintf('    Laplacian vertical damping %.2e, timescale = %.4f hours\n', Av,TAv)
