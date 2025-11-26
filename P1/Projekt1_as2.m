close all;
clear
clc
format long


proj1(101, 0);

function [V, V_an, h]=proj1(m, upwind)
x_l=-2;
x_r=4;              
x_0=1;
LL = x_r-x_l;
m1 = round(m*(x_0-x_l)/LL);
m2 = m-m1;

t_1=1.8;                   
CFL=0.05;
n=2*m;
h=(x_r-x_l)/(m-1);   

dense1=1;
c1=1;
dense2=2;
c2=2;

beta=0;
r=0.1;
A=[0, 1; 1, 0];
C12=[[1/(dense1*c1^2), 0; 0, dense1],
     [1/(dense2*c2^2), 0; 0, dense2]];
D=[beta, 0; 0, 0];
I2=eye(2);
e1=[1 1];
T = 8/5;
R = 3/5;

x12=[linspace(x_l,x_0,m1)',
   linspace(x_0,x_r,m2)';]; % ÄNDRA

    k=CFL*h;                % Time step 
    max_itter=floor(t_1/k);

    m12 = [m1, m2];
    for i = 1:2
        m = m12(i);
        n=2*m;
        C = C12(i);
        I=eye(n);

        SBP6;                   
        SBP7_Upwind;  

        L12 = [[kron(e1,e_1');kron(e1,e_m')],
              [kron(e1,e_1');kron(e1,e_m')]];

        % Construct the projection operator
        L=[kron(e1,e_1');kron(e1,e_m')];  % Boundary operator
        HII=kron(I2,HI);
    
        P=I-HII*L'*((L*HII*L')\L);
        
        %Solution matrix 
        if upwind
            B=-P*([0*Dp Dp;Dm Dm*0])*P;
        else
            B=P*(kron(-A*C^(-1),D1)+kron(-D*C^(-1),eye(m)))*P;
        end
        
        V=zeros(n,1);           % Numerical solution
        V_an=zeros(n,1);
    
        x=x12(i);	% discrete x values
        
        %%% Initialize
    
        t=0.0;
    
        V(1:m) = exp(-((x-0)./r).^2) + exp(-((x+0)./r).^2);
        V(m+1:n) = exp(-((x-0)./r).^2) - exp(-((x+0)./r).^2);
        
        V_an(1:m)= -exp(-((x+LL-t_1)/r).^2) - exp(-((x-LL+t_1)/r).^2);
        V_an(m+1:n)= exp(-((x-LL+t_1)/r).^2) - exp(-((x+LL-t_1)/r).^2);
        %%%%%%%%%%%%% RK4 time integration %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    
        for nr_itter=1:max_itter
    
            w1=B*V;
            w2=B*(V+k/2*w1);
            w3=B*(V+k/2*w2);
            w4=B*(V+k*w3);
    
            V=V+k/6*(w1+2*w2+2*w3+w4);
    
            %t=t+k;
            % 
            % figure(10+i);
            % plot(x,V(1:m),'r',x,V(m+1:n),'b--','LineWidth',1)
            % title(['Numerical solution at t = ',num2str(t_1), ', m = ', num2str(m)]);
            % legend('p','v')
            % xlabel('x');
            t=t+k;
    
        end
    end
        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%


figure(2);
plot(x,V(1:m),'r',x,V(m+1:n),'b--','LineWidth',1)
title(['Numerical solution at t = ',num2str(t_1), ', m = ', num2str(m)]);
legend('p','v')
xlabel('x');


figure(3)
ee=eig(h*B);
plot(real(ee),imag(ee),'*','MarkerSize',8);
xlabel('\Re(h\cdotB)');ylabel('\Im(h\cdotB)');

    if upwind
        title(['Eigenvalues to h\cdot B, m=',num2str(m),' 7th order SBP'])
    else
        title(['Eigenvalues to h\cdot B, m=',num2str(m),' 6th order SBP'])
    end

figure(4)
plot(x,V_an(1:m),'r',x,V_an(m+1:n),'b--','LineWidth',1)
title(['Analytical solution at t = ', num2str(t_1)]);
legend('p','v')
xlabel('x');
end