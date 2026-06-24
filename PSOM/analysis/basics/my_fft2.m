function [Kx,Ky,P2]=my_fft2(x,y,f)

    M=length(x);  N=length(y);
    dx=x(2)-x(1); dy=y(2)-y(1);
    dkx=1/M/dx;   dky=1/N/dy;

    % FFT2
    P2=abs(fft2(f))/M/N;
    P2=fftshift(P2);
%     P1=P2(1:M/2+1,1:N/2+1);
%     P1(2:end-1,2:end-1)=2*P1(2:end-1,2:end-1);

    % wavenumber spectrum
%     kx=0:dkx:1/2/dx;
%     ky=0:dky:1/2/dy;
    kx=-1/2/dx:dkx:1/2/dx; kx=kx(1:end-1);
    ky=-1/2/dy:dky:1/2/dy; ky=ky(1:end-1);
    Kx=repmat(kx',1,length(ky));
    Ky=repmat(ky,length(kx),1);
end