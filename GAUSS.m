function [r,s,w]=GAUSS
% GAUSS  Points et poids de Gauss 3x3 pour l'element Q8 (produit tensoriel
%        de la regle a 3 points : points +-sqrt(0.6) et 0, poids 5/9, 8/9, 5/9).
%
%   Ordre des 9 points : 4 coins, 4 milieux de cotes, centre
%                        (0,-a) (a,0) (0,a) (-a,0), puis (0,0).
%   Poids : coin 5/9*5/9, milieu de cote 5/9*8/9, centre 8/9*8/9 ;
%   leur somme vaut 4 (aire de l'element de reference [-1,1]^2).

w1=5/9;
w2=8/9;
w11=w1^2;           % coins             (25/81)
w12=w1*w2;          % milieux de cotes  (40/81)
w22=w2^2;           % centre            (64/81)
a=0.6^0.5;
r=[-a  a  a  -a  0  a  0  -a  0];
s=[-a -a  a   a -a  0  a   0  0];
w=[w11  w11  w11  w11  w12  w12  w12  w12  w22];
