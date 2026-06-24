clear, close all

load("new.mat")
Unew=U; Vnew=V; Tnew=T; Hnew=H;

load("old.mat")
Uold=U; Vold=V; Told=T; Hold=H;

fprintf('Error in U = %.2e \n',max(abs(Unew-Uold),[],"all"))
fprintf('Error in V = %.2e \n',max(abs(Vnew-Vold),[],"all"))
fprintf('Error in T = %.2e \n',max(abs(Tnew-Told),[],"all"))
fprintf('Error in H = %.2e \n',max(abs(Hnew-Hold),[],"all"))