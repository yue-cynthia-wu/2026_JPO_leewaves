clear, close all, addpath('..')
p_g=9.81; p_f=1.3e-4; p_N=1e-3; p_R0=1027;
p_Nt=1; p_Nb=47;

% nx=120; nw=60+1; ne=nw+nx-1; % ten wavelengths
% nx=24; nw=108+1; ne=nw+nx-1; % two wavelengths
nx=24; nw=60+nx*4+1; ne=nw+nx-1; % two wavelengths

ny=200; ns= 0+1; nn=ns+ny-1;

iT=1:20; % entire time vector in days
iT_ave=10:18; % quasi-stationary state in days

filename=strcat('grid.nc');
XC=ncread(filename,'X' )'; xc=XC(nw:ne); % center
YC=ncread(filename,'Y' )'; yc=YC(ns:nn); % center
ZC=ncread(filename,'Z' )'; % center

Nx=length(XC); dx=XC(2)-XC(1);
Ny=length(YC); dy=YC(2)-YC(1); 
Nz=length(ZC); dz=ZC(2)-ZC(1);

clear filename
save('data0_frame.mat')

main2_time_average
main3_terms
main4_budget