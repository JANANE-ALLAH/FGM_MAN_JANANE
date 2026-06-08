function [bo,b1,b2,ao,a1,a2,fin,dU,Vn,Un,nsig,nteta]=intial(dt,nnoeud,ndl,P,nelt)
alpha=1/4 ; 
Bta=1/2;
ao=(1/((dt^2)*alpha));
a2=(1/(2*alpha))-1 ;
b1=dt*(1-Bta) ;
b2=dt*Bta  ;
bo=1;
a1=(1/(dt*alpha));              
        
dU=zeros(nnoeud*ndl,P);         % Deplacement
Vn=zeros(nnoeud*ndl,1);         % viteese
Un=zeros(nnoeud*ndl,1);
fin=0;

[r,s,w]=GAUSS;ng=size(r,2);
nsig = ng*3*nelt;                   % la taille du vecteur de contrainte
nteta = ng*4*nelt;                  % la taille du vecteur teta

end