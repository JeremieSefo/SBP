% Project 1 in PDE course 2924
% Solves the 1D Wave equations, 
% C*u_t=A*u_x,
%
% A = [ 0 1    C = [ c1 0
%       1 0]         0 c2]
%
% Testing djump in parameters
% Here with two walls distance d
% between them
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
clear all;
close all;

% Accuracy of the SBP
ordning=70;

time_order=4; % Standard RK4, 6 equals the sixth order RK method

% How often to update the movie
n_step=100;

scrsz = get(0,'ScreenSize');
figure('Position',[scrsz(3)/2 scrsz(4) scrsz(3)/2 scrsz(4)])
%clc;

vidObj = VideoWriter('Wave3.mp4','MPEG-4');
open(vidObj);

L1=[1 0];L2=[0 1]; % Pick out variable

c1=1;
c2=2;
rho1=1;
rho2=2;
Wall=0.2;
Inner=0.6;

%Damping
beta1=0;
beta2=0;

L_L=L1;
L_R=L1;

L_L=[1 c1];
L_R=[1 -c1];

CFL=0.001; %CFL=k/h
rr=0.1 %of Gaussian
T=10; %

m_start=2001;
antal=1;
t_1=5;

%t_1=2;



x_l=-4;x_r=6;bredd=x_r-x_l;
y_d=-0.5;y_u= 1.5;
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
    dt=1e-4;
   
    max_itter=floor(t_1/dt);
   
    I2=eye(2);
    e_1=zeros(m,1);e_1(1)=1;
    e_m=zeros(m,1);e_m(m)=1;
    E=eye(m);
    Z=zeros(m);

    mn=(m-1)/2;
    

    rho=ones(1,m)*rho1;
    c=ones(1,m)*c1;
    beta=zeros(1,m);

    for i=mn:m
        if x(i) <= 1+Wall   
            rho(i)=rho2;
            c(i)=c2;
            beta(i)=beta2;
        end
        if x(i) >= 1+Inner+Wall && x(i)<=1+Inner+2*Wall  
            rho(i)=rho2;
            c(i)=c2;
            beta(i)=beta2;
        end
        % if x(i) > 1+Wall && x(i)<1+Inner+Wall  
        %     rho(i)=1/2;
        %     c(i)=1/2;
        %     beta(i)=beta2;
        % end
    end


    % rho=ones(1,m);rho(mn+1:m)=400;
    % c=ones(1,m);c(mn+1:m)=10;
    %rho=ones(1,m);rho(mn+1:m)=2;
    %c=ones(1,m);c(mn+1:m)=c2;


      
    A=[diag(c.^2.*rho) Z;Z  diag(1./rho)];
    D=[diag(beta) Z;Z  Z];
    H2=inv(A)*kron(I2,H);
    HI2=inv(H2);
    LL=[kron(L_L,e_1');kron(L_R,e_m')]; % Dirichlet
    
   %LL=kron(I2,e_1'-e_m');  % Periodic
    P=eye(2*m)-HI2*LL'*inv(LL*HI2*LL')*LL;
    if (ordning==2 || ordning==4 || ordning==6 || ordning==8 || ordning==109 || ordning==111 || ordning==666 || ordning==888  || ordning==101)
        %S=0.5*AD;
        %S=0*AD;
        S=0*D1;
        Dp=D1+S;Dm=D1-S;
        %Dp=D1;Dm=D1;
    end
      
  
      C=-P*A*([Z Dp;Dm Z] + D)*P;
      C=sparse(C);




  
    
felet=zeros(max_itter+1,1);	% Error vector

uc1=exp(-((x-t)/rr).^2)';
uc2=-exp(-((x+t)/rr).^2)';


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

     
Plotta_Wave_1D_p; % Plott the solution and generate a movie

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
        Plotta_Wave_1D_p; % Plott the solution and generate a movie
    end

    % Analytic slolution after t=2
    tt=2.0-t;
    %tt=0.2;
    %tt=1.8;
    uc1=exp(-((x-tt)/rr).^2)';
    uc2=-exp(-((x+tt)/rr).^2)';
    exakt(1:m)=uc1-uc2;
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
axis([x_l x_r -2.1 2.1]);
grid;xlabel('x');
legend('v^{(1)}','v^{(2)}')
ax = gca;          % current axes
ax.FontSize = 16;


if antal == 10
    figure(3)
    ee=eig(full(hx*C));plot(real(ee),imag(ee),'*')
    grid
    xlabel('\Re')
    ylabel('\Im')
    title('Eigenvalues')
    max(real(ee))
    max(imag(ee))

end

figure(4);
plot(x,rho,'r',x,c,'b--','LineWidth',2);
title('Sound speed and density');
axis([x_l x_r 0.9 2.1]);
grid;xlabel('x');
legend('\rho (x)','c(x)')
ax = gca;          % current axes
ax.FontSize = 16;


figure(5);
plot(x,beta,'g','LineWidth',2);
title('Damping');
axis([x_l x_r -0.5 10.5]);
grid;xlabel('x');
legend('\beta (x)')
ax = gca;          % current axes
ax.FontSize = 16;

% y=linspace(0,1,m);
% figure(6);
% plot(y,sin(2*pi*y),'r',y,sin(10*pi*y),'b--','LineWidth',2);
% title('Soundwaves - wavelength \lambda');
% axis([0 1 -1.1 1.1]);
% grid
% %grid;xlabel('x');
% legend('\lambda=1','\lambda=0.2')
% ax = gca;          % current axes
% ax.FontSize = 16;
% 
% y=linspace(0,1,m);
% figure(7);
% plot(y,2*sin(2*pi*y),'r',y,sin(10*pi*y),'b--','LineWidth',2);
% title('Ljudvågor - våglängd (\lambda) och amplitud (A)');
% axis([0 1 -2.1 2.1]);
% %grid
% grid;xlabel('x [m]');ylabel('A [Pa]')
% legend('\lambda=1, A=2','\lambda=0.2, A=1')
% ax = gca;          % current axes
% ax.FontSize = 16;