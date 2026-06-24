CDF1=strcat('lee_full_',sprintf('%05d',Nstep),'.cdf');
CDF2=strcat('lee_face_',sprintf('%05d',Nstep),'.cdf'); %ncdisp(fileName2);
% -------------------------------------------------------------------------
u     =ncread(CDF1,'u');      
v     =ncread(CDF1,'v');      
w     =ncread(CDF1,'w');      
rho   =ncread(CDF1,'rho');    
outAdu=ncread(CDF1,'advcU');  
outAdv=ncread(CDF1,'advcV');  
outAdw=ncread(CDF1,'advcW');  
outAdb=ncread(CDF1,'advcT');  
outDiu=ncread(CDF1,'dissUh')+ncread(CDF1,'dissUv'); 
outDiv=ncread(CDF1,'dissVh')+ncread(CDF1,'dissVv'); 
outDiw=ncread(CDF1,'dissWh')+ncread(CDF1,'dissWv'); 
outDib=ncread(CDF1,'dissTh')+ncread(CDF1,'dissTv'); 
outReu=ncread(CDF1,'restU');  
outReb=ncread(CDF1,'restT');
% uf    =ncread(CDF2,'uf');   
% vf    =ncread(CDF2,'vf'); 
wf    =ncread(CDF2,'wf');  
pf    =ncread(CDF2,'ptfz');
% -------------------------------------------------------------------------
u     =     u(2:end-1,2:end-1,2+p_Nf:end-1);
v     =     v(2:end-1,2:end-1,2+p_Nf:end-1);
w     =     w(2:end-1,2:end-1,2+p_Nf:end-1);
rho   =   rho(2:end-1,2:end-1,2+p_Nf:end-1);
outAdu=outAdu(2:end-1,2:end-1,2+p_Nf:end-1);
outAdv=outAdv(2:end-1,2:end-1,2+p_Nf:end-1);
outAdw=outAdw(2:end-1,2:end-1,2+p_Nf:end-1);
outAdb=outAdb(2:end-1,2:end-1,2+p_Nf:end-1);
outDiu=outDiu(2:end-1,2:end-1,2+p_Nf:end-1);
outDiv=outDiv(2:end-1,2:end-1,2+p_Nf:end-1);
outDiw=outDiw(2:end-1,2:end-1,2+p_Nf:end-1);
outDib=outDib(2:end-1,2:end-1,2+p_Nf:end-1);
outReu=outReu(        2:end-1,2+p_Nf:end-1);
outReb=outReb(        2:end-1,2+p_Nf:end-1);
% uf=uf(:,:,1:end-p_Nf);
% vf=vf(:,:,1:end-p_Nf);
wf=wf(:,:,1:end-p_Nf);
pf=pf(:,:,1:end-p_Nf);
% -------------------------------------------------------------------------
b=-p_g*(rho-rho_star)/p_R0;
outAdb=outAdb-w.*diffxy(zc,rho_star,3,1); % subtract background advection;
outAdb=outAdb *(-p_g/p_R0);
outDib=outDib *(-p_g/p_R0);
outReb=outReb *(-p_g/p_R0);
% -------------------------------------------------------------------------