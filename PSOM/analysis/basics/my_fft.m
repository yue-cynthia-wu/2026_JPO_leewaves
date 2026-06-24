function [f,P1]=my_fft(t,X)

    if 0 % Test profile
        clear, close all
        p_dt=60; p_1D=30; p_day=[5 15]; 
        it_1D=p_day(1)*3600*24/p_1D/p_dt:p_day(2)*3600*24/p_1D/p_dt; % index for 1D data
        t=it_1D*p_1D*p_dt/(3600*24);
    %     X=sin(2*pi/.5*t) + 0.7*sin(2*pi/1*t) + .1*t +.2*randn(size(t));
        X=sin(2*pi/.5*t) + .2*randn(size(t));
    end
    if mod(length(t),2), t=t(1:end-1); X=X(1:end-1); end
    
    %% https://www.mathworks.com/help/matlab/ref/fft.html
    L=length(t);
    Fs=1/(t(2)-t(1));
    Y = fft(X);
    P2 = abs(Y/L);
    P1 = P2(1:L/2+1);
    P1(2:end-1) = 2*P1(2:end-1);
    f = Fs*(0:(L/2))/L;
    
    %% Dominant period
    % % f=f(3:end); P1=P1(3:end);
    % f0=f((P1==max(P1(2:end)))); % remove 0 frequency
    % tau=1/f0;
    
    %% Plot
    if 0
        figure(1001)
        subplot(211)
        plot(t,X,'x-'), grid on
        title('Time series')
        ylabel('u (t)')

        subplot(212)
        plot(1./f,P1,'x-'), grid on
        title('Single-Sided Amplitude Spectrum')
        xlabel('time (day)'), ylabel('fft(u)')
    end

end