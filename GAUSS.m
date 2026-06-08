function [r,s,w]=GAUSS

w1=5/9;
w2=8/9;
w11=w1^2;
w22=w2^2;
w12=w1*w2;
a=0.6^0.5;
r= [-a  a  a  -a  0  a  0  -a  0];
s=[-a -a  a   a -a  0  a   0  0];
w=[w11  w11  w11  w11  w22  w22  w22  w22  w12 ];
