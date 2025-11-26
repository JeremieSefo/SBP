% Project 1 in PDE course 2924
% Solves the 1D Wave equations, 
% C*u_t + A*u_x = 0,
%
% A = [ 0 1    C = [ c1 0
%       1 0]         0 c2]
%
% Checking convergence
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
clear all;
close all;

% Accuracy of the SBP
ordning=70;

time_order=4; % Standard RK4, 6 equals the sixth order RK method

% How often to update the movie
n_step=1000;

scrsz = get(0,'ScreenSize');
figure('Position',[scrsz(3)/2 scrsz(4) scrsz(3)/2 scrsz(4)])
%cl     c;

vidObj = VideoWriter('Wave.avi');
open(vidObj);

B=[1 0
   0 1];

A=[0 1
   1 0];


L1=[1 0];L2=[0 1]; % Pick out variable: pressure p or velocity v


L_L=L1;
L_R=L1;

CFL=0.05; %CFL=k/h
rr=0.1; %Width of Gaussian
T=10; %

m_start=101;
antal=5; %number of frames?
t_1=1.8;
%t_1=0;

%t_1=2;


W=1;
x_l=-W;x_r=W;bredd=x_r-x_l;
y_d=-2.1;y_u= 2.1;
L=bredd;

storlek=zeros(antal,1);
hi=zeros(antal,1);
storlek(1)=m_start;

konv=zeros(antal-1,1);
differens=zeros(antal,1);

hi(1)=bredd/(storlek(1)-1);         

for j=2:antal
  if (j==2)
  storlek(j)=100+storlek(j-1);
  elseif (j==3) 
    storlek(j)=200+storlek(j-1);
    elseif (j==4)
    storlek(j)=200+storlek(j-1);
  else
    storlek(j)=200+storlek(j-1);
  end
  hi(j)=bredd/(storlek(j)-1);
end


for i=1:antal
    m=storlek(i);
    h=hi(i);
    n=2*m;
    
    x=linspace(x_l,x_r,m);	  % x points
    Val_operator_2024;
    
    t=0; 
    hx=L/(m-1);
    dt=CFL*hx;               % CFL
    %dt=1e-4;
   
    max_itter=floor(t_1/dt);
    
    beta=0; %reaction term
    I2=eye(2);
    e_1=zeros(m,1);e_1(1)=1; %picking left boundary x_l
    e_m=zeros(m,1);e_m(m)=1; %picking right boundary x_r
    E=eye(m);
    Z=zeros(m);
    HI=inv(H);
    HI2=kron(I2,HI);
    LL=[kron(L_L,e_1');kron(L_R,e_m')]; % Dirichlet, p=0, x_l and v=0, x_r
    e1=[1 0];e2=[0 1]; % Pick out variable
    LL=[kron(e1,e_1');
        kron(e1,e_m')]; % Dirichlet, p=0, x_l , x_r
    % LL=[kron(e1+e2,e_1');
    %     kron(e1-e2,e_m')]; % Characteristic BC, p+v=0, x_l ; p-v=0, x_r    
   %LL=kron(I2,e_1'-e_m');  % Periodic
    P=eye(2*m)-HI2*LL'*inv(LL*HI2*LL')*LL;
    % if (ordning==2 || ordning==4 || ordning==6 || ordning==8 || ordning==109 || ordning==111 || ordning==666 || ordning==888  || ordning==101)
    %     %S=0.5*AD;
    %     %S=0*AD;
    %     S=0*D1;
    %     Dp=D1+S;Dm=D1-S;
    %     %Dp=D1;Dm=D1;
    %end
      % Assume \beta = 0. So D = 0 : no reaction term. 
      % Also, \rho = 1 = c. So, C = Identity
      %M=-P*[Z Dp;Dm Z]*P; %Upwind: kron(A, Dx) with Dp = D+, Dm = D-
      M=-P*[Z+beta*E Dp;Dm Z]*P; %Upwind: kron(A, Dx) with Dp = D+, Dm = D-
      %SBP2_BV3;          %Central FD
      %M=-P*[Z+beta*E D1;D1 Z]*P;
     
      C=sparse(M);
%eigenvals(hx * M);
% implay('Wave.avi', 1) 
% plot(real(eig(M)), imag(eig(M)), 'o');





  
    
felet=zeros(max_itter+1,1);	% Error vector
% Till here, t = 0
uc1=exp(-((x-t)/rr).^2)';
uc2=-exp(-((x+t)/rr).^2)';

% uc1=-exp(-((x-t)/rr).^2)';
% uc2=exp(-((x+t)/rr).^2)';



% figure(1);
% plot(x,uc1,'r',x,uc2,'b');

exakt=zeros(n,1);	        % Analytiska l?sningen
exakt(1:m)=-(uc2-uc1);
exakt(m+1:n)=uc2+uc1;
exakt_0=exakt;

V=zeros(n,1);	                % L?sningsvektorn
V(1:m,1)=-(uc2-uc1);
V(m+1:n,1)=uc2+uc1;
felet(1)=sqrt(h)*norm(V-exakt);

     
%Plotta_Wave_1D; % Plott the solution and generate a movie

%%
%%%%%%%%%%%%% RK time integration %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
[s,aa,bb,cc] = RKparameters(time_order);
K = zeros(n,s); 
% Matris för att lagra stages
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% 
 
%%% Time-stepping %%%%%%%%%%%%%
for j=1:max_itter
    for mm = 1:s
        u_temp = V;
        for l = 1:mm-1
            u_temp = u_temp + dt*aa(mm,l)*K(:,l);
        end        
        K(:,mm) = C*u_temp;
    end
 
    % Update
    for mm=1:s
        V = V + dt*bb(mm)*K(:,mm);
    end
    t = t+dt;

    if mod(j,n_step)==0
        Plotta_Wave_1D; % Plott the solution and generate a movie
    end

    % Analytic slolution after t=2
    tt=2.0-t;
    %tt=0.2;
    %tt=1.8;
    uc1=exp(-((x-tt)/rr).^2)';
    uc2=-exp(-((x+tt)/rr).^2)';
    
    % uc1=-exp(-((x-tt)/rr).^2)';
    % uc2=exp(-((x+tt)/rr).^2)';


    exakt(1:m)=-(uc1-uc2);
    exakt(m+1:n)=uc1+uc2;

    

    felet(j+1)=sqrt(h)*norm(V-exakt);

    %felet(j+1)=sqrt(h)*norm(V-exakt_0);
        
end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
  
  differens(i)=felet(max_itter+1);
  
end
 close(vidObj);
 tiden=linspace(0,t_1,max_itter+1);
 
 for j=1:antal-1
 konv(j,:)=log10(differens(j,:)./differens(j+1,:))/log10(hi(j)/hi(j+1));
 end 
 
disp(' ');
disp(' ');
disp('____________________________________________________________________');
disp(' ');
disp([sprintf('m =%3d   ', storlek),'   ',ordningstyp]);
disp('____________________________________________________________________');
disp(' ');
disp(' ');

disp(' ');
disp(' ');
disp('| Exakt- Diskret | Samt Konvergens')
disp('------------------');
disp('  m       L2-felet     Konvergens ');



for i=1:antal
  if i==1
   disp(['$',sprintf('%3d',storlek(i)),'$ ',sprintf('& %1.2f ',log10(differens(i))),sprintf('& %1.2f ',0),'\\']);
  else
      disp(['$',sprintf('%3d',storlek(i)),'$ ',sprintf('& %1.2f ',log10(differens(i))),sprintf('& %1.2f ',konv(i-1)),'\\']);
  end
  
end 


%  figure;
%  subplot(2,1,1)
%  plot(x,exakt(1:m),'r',x,exakt(m+1:n),'b--');
%  subplot(2,1,2)
%  plot(x,V(1:m,old),'r',x,V(m+1:n,old),'b--');
 
figure(2);
plot(x,V(1:m,1),'r',x,V(m+1:n,1),'b--','LineWidth',1);
title(['Numerical solution at t = ',num2str(t_1)]);
axis([x_l x_r -1.1 1.1]);
grid;xlabel('x');
legend('p','v')
ax = gca;          % current axes
ax.FontSize = 16;


if antal == 1
    figure(3)
    ee=eig(full(hx*C));plot(real(ee),imag(ee),'*')
    grid
    xlabel('\Re')
    ylabel('\Im')
    title('Eigenvalues')
    max(real(ee))
    max(imag(ee))

end

