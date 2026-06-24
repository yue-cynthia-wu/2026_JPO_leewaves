function varfz = my_facevalue(varc)
% Cubic interpolation in multigrid method
% y_{1.5}=(-y_{0}+9y_{1}+9y_{2}-y_{3})/16
% https://en.wikipedia.org/wiki/Polynomial_interpolation
% Example:
%     varc(:,:,1) = ones(4,5)*0;
%     varc(:,:,2) = ones(4,5)*1;
%     varc(:,:,3) = ones(4,5)*2;
%     varc(:,:,4) = ones(4,5)*0;
% ---------------------------------------------------------------------
[NI,NJ,NK] = size(varc); % has ghost cells
if NK >= 2
    varfz = zeros(NI,NJ,NK-1);
    for k=1:NK-1
        if (k==1) || (k==NK-1)
            k0 = k; kp1= k+1;
            xa = 0.5;
            for j=1:NJ 
            for i=1:NI 
                varfz(i,j,k)= xa*(varc(i,j,k0) + varc(i,j,kp1));          
            end % end i
            end % end k
        else 
            k0 = k;    km1= k-1;
            kp1= k+1;  kp2= k+2;
            xa = 9/16; xb = -1/16;
            for j=1:NJ
            for i=1:NI 
                varfz(i,j,k)= xa*(varc(i,j,k0 ) + varc(i,j,kp1))...
                            + xb*(varc(i,j,km1) + varc(i,j,kp2));          
            end % end i
            end % end j
        end
    end % end k
end % end if

% varfz(:,:,1)
% varfz(:,:,2)
% varfz(:,:,3)
% ---------------------------------------------------------------------
end