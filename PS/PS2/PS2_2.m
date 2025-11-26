%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%                                      %%%
%%% Hyperbolic system (2 components)     %%%
%%%                                      %%%
%%% Solved with SBP-Projection           %%%
%%%                                      %%%
%%% Solution to part d) in the second    %%%
%%% problemsolving in the course         %%%
%%% Scientific Computing for PDE         %%%
%%%                                      %%%
%%% Date: Nov 28 2024                    %%%
%%% Author: Ken Mattsson                 %%%
%%%                                      %%%
%%%                                      %%%
%%%                                      %%%
%%%  u_t =Au_x      ,  -1<= x <=1        %%%
%%%  u^{1}=0        , x=-1               %%%
%%%  u^{1}+u^{2}=0  , x=1                %%% 
%%%                                      %%%
%%%                                      %%%
%%% Initial data                         %%%
%%% u^{1}(x,0)=exp(-(6*x)^2),            %%%
%%% u^{2}(x,0)=0                         %%%
%%%                                      %%%
%%%                                      %%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

close all;

x_l=-1;x_r=1;               % The boundaries of the domain
t_1=10;                     % End time
CFL=0.5;                    % CFL number limit at 0.73 for SBP6. 0.68 for SBP7
m=101;                      % Number of gridpoints
n=2*m;
h=(x_r-x_l)/(m-1);          % Grid step


A=[2,1;1 0];
I2=eye(2);
I=eye(n);
e1=[1 0];
e2=[0 1];


    k=CFL*h;                % Time step 
    max_itter=floor(t_1/k);
    
    upwind=0;               % (1) if upwind SBP
    SBP6;                   % Construct 6th order SBP

    upwind=1;               % (1) if upwind SBP
    SBP7_Upwind;                   % Construct 6th order SBP


    % How often to update the movie
    n_step=20;

    scrsz = get(0,'ScreenSize');
    figure('Position',[scrsz(3)/2 scrsz(4) scrsz(3)/2 scrsz(4)])
    vidObj = VideoWriter('System.mp4','MPEG-4');
    open(vidObj);

    theAxes=[x_l x_r -1 2.5]; % Regarding the figure

    % Construct the projection operator

    L=[kron(e1,e_1');kron(e1+e2,e_m')];  % Boundary operator
    HII=kron(I2,HI);

    P=I-HII*L'*((L*HII*L')\L);

    %Solution matrix 
    if upwind
        B=P*([2*Dp Dp;Dm Dm*0])*P;
    else
        B=P*(kron(A,D1))*P;
    end
    
    
    V=zeros(n,1);           % Numerical solution

    x=linspace(x_l,x_r,m)';	% discrete x values
    
    %%% Initialize

    t=0.0;

    V(1:m)=exp(-(6*x).^2);
    

    %%%%%%%%%%%%% RK4 time integration %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

    for nr_itter=1:max_itter

        w1=B*V;
        w2=B*(V+k/2*w1);
        w3=B*(V+k/2*w2);
        w4=B*(V+k*w3);

        V=V+k/6*(w1+2*w2+2*w3+w4);

        t=t+k;

        if mod(nr_itter,n_step)==0
            Plotta_1D_System; % Plott the solution and generate a movie
        end

    end

    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

    close(vidObj);

figure(2);
plot(x,V(1:m),x,V(m+1:n),'LineWidth',1);
%plot(x,V(1:m,1),'r','LineWidth',1);
title(['Numerical solution at t = ',num2str(t_1)]);
legend('u^{1}','u^{2}')
xlabel('x');ylabel('v');
ax = gca;          % current axes
ax.FontSize = 16;

if m==101
    figure(3)
    ee=eig(h*B);
    plot(real(ee),imag(ee),'*','MarkerSize',8);
    title('Eigenvalues to h\cdot B, m=101, 6th order SBP')

    xlabel('\Re(h\cdotB)');ylabel('\Im(h\cdotB)');
    ax = gca;          % current axes
    ax.FontSize = 16;
end


