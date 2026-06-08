function [N,G,detJ]=FForme(r,s,x,z)

a=x(3)-x(1);
b=z(5)-z(3);
% 
N1=-(1-r)*(1-s)*(1+r+s)/4;
N2=(1-r^2)*(1-s)/2;
N3=-(1+r)*(1-s)*(1-r+s)/4;
N4=(1+r)*(1-s^2)/2;
N5=-(1+r)*(1+s)*(1-r-s)/4;
N6=(1-r^2)*(1+s)/2;
N7=-(1-r)*(1+s)*(1+r-s)/4;
N8=(1-r)*(1-s^2)/2;

N=[ N1  0   N2  0   N3  0   N4  0   N5  0   N6  0   N7  0   N8  0;
    0   N1  0   N2  0   N3  0   N4  0   N5  0   N6  0   N7  0   N8];

DNX1=(1-s)*(2*r+s)/4;
DNX2=-(1-s)*r;
DNX3=(1-s)*(2*r-s)/4;
DNX4=(1-s^2)/2;
DNX5=(1+s)*(2*r+s)/4;
DNX6=-(1+s)*r;
DNX7=(1+s)*(2*r-s)/4;
DNX8=-(1-s^2)/2;

DNY1=(1-r)*(r+2*s)/4;
DNY2=-(1-r^2)/2;
DNY3=-(1+r)*(r-2*s)/4;
DNY4=-(1+r)*s;
DNY5=(1+r)*(r+2*s)/4;
DNY6=(1-r^2)/2;
DNY7=-(1-r)*(r-2*s)/4;
DNY8=-(1-r)*s;

G1=(2/a)*[DNX1  0   DNX2  0   DNX3  0   DNX4  0   DNX5  0   DNX6  0   DNX7  0   DNX8  0];
G2=(2/b)*[DNY1  0   DNY2  0   DNY3  0   DNY4  0   DNY5  0   DNY6  0   DNY7  0   DNY8  0];
G3=(2/a)*[  0  DNX1  0   DNX2  0   DNX3  0   DNX4  0   DNX5  0   DNX6  0   DNX7  0   DNX8];
G4=(2/b)*[  0  DNY1  0   DNY2  0   DNY3  0   DNY4  0   DNY5  0   DNY6  0   DNY7  0   DNY8];

G=[ G1
    G2
    G3
    G4];

detJ=a*b/4;

end