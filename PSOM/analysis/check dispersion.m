N=1e-3;
k=2*pi/1200;
f=1.3e-4;

% Above 500 m
U=0.01;
m=sqrt(N^2*k^2/(2*f*k*U+k^2*U^2));
lambda_z=2*pi/m

% Around 1700 m
U=0.1;
l=k;
k=sqrt(k^2+l^2);
m=sqrt(N^2*k^2/(2*f*k*U+k^2*U^2));
lambda_z=2*pi/m

