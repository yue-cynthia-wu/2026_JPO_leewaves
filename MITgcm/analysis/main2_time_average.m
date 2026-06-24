clear, close all, addpath('..'), addpath('basic')
load('data0_frame.mat','iT_ave','nw','ne','ns','nn','xc','ZC','p_R0')
iPlot=1; iSavePlot=1;

filename='state.nc';
u=ncread(filename,'U'); u=squeeze(mean(u(nw:ne,ns:nn,:,iT_ave+1),4));
v=ncread(filename,'V'); v=squeeze(mean(v(nw:ne,ns:nn,:,iT_ave+1),4));
w=ncread(filename,'W'); w=squeeze(mean(w(nw:ne,ns:nn,:,iT_ave+1),4));

filename='RHOAnoma.nc';
rho=ncread(filename,'RHOAnoma'); rho=squeeze(mean(rho(nw:ne,ns:nn,:,iT_ave),4))+p_R0;

filename=strcat('phiHyd.nc');
p=ncread(filename,'phiHyd'); % is function of zc
p=squeeze(mean(p(nw:ne,ns:nn,:,iT_ave),4));

filename=strcat('terms.nc');
termTAdv_u=-ncread(filename,'Um_Advec'); termTAdv_u=squeeze(mean(termTAdv_u(nw:ne,ns:nn,:,iT_ave),4));
termTAdv_v=-ncread(filename,'Vm_Advec'); termTAdv_v=squeeze(mean(termTAdv_v(nw:ne,ns:nn,:,iT_ave),4));
termTCor_u=-ncread(filename,'Um_Cori' ); termTCor_u=squeeze(mean(termTCor_u(nw:ne,ns:nn,:,iT_ave),4));
termTCor_v=-ncread(filename,'Vm_Cori' ); termTCor_v=squeeze(mean(termTCor_v(nw:ne,ns:nn,:,iT_ave),4));
termIDis_u= ncread(filename,'Um_Diss' ); termIDis_u=squeeze(mean(termIDis_u(nw:ne,ns:nn,:,iT_ave),4));
termIDis_v= ncread(filename,'Vm_Diss' ); termIDis_v=squeeze(mean(termIDis_v(nw:ne,ns:nn,:,iT_ave),4));

if iPlot
    figure, pcolor(xc/1e3,ZC,squeeze(w(:,end/2,:))'), shading interp
    clim([-1 1]*4e-3), colormap(bluewhitered), colorbar
    xlabel('$x$ (km)','Interpreter','latex'), ylabel('$z$ (m)','Interpreter','latex')
    title('$w$','Interpreter','latex')
    if iSavePlot, saveas(gcf,'wxz.png'), end
end

clear iPlot iSavePlot filename
clear nw ne ns nn xc ZC p_R0 % in data0.mat
save('data2_time_average.mat')