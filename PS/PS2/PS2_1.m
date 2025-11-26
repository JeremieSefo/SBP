%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%                                      %%%
%%% Advection diffusion eq.              %%%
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
%%%  u_t =au_x+bu_xx,  -1<= x <=1        %%%
%%%  u=0            , x=-1               %%%
%%%  au+2bu_x=0     , x=1                %%% 
%%%                                      %%%
%%%                                      %%%
%%% Initial data                         %%%
%%% u(x,0)=exp(-(6*x)^2)                 %%%
%%%                                      %%%
%%%                                      %%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

close all;
a=1;b=1;

x_l=-2;x_r=2;               % The boundaries of the domain
t_1=2;                      % End time

% CFL number Limit is  0.52 with Projection when a=1, b=1; i.e. k=0.52*h^2;
CFL=0.52;                   
m=101;                      % Number of gridpoints
h=(x_r-x_l)/(m-1);          % Grid step

% How often to update the movie
    n_step=100;


    scrsz = get(0,'ScreenSize');
    figure('Position',[scrsz(3)/2 scrsz(4) scrsz(3)/2 scrsz(4)])

    vidObj = VideoWriter('Scalar.mp4','MPEG-4');
    open(vidObj);


    
    theAxes=[x_l x_r 0 1.5]; % Regarding the figure

    I=eye(m);

    SBP4;                   % Construct 4th order SBP
                            % Projection
                            % Construct the projection operator
    if b==0
        L=e_m';             % Boundary operator
        k=CFL*h;            % Time step
    else
        L=[e_1';a*e_m'+2*b*d_m];     % Boundary operator
        %L=[e_1';(2*a/b)*e_m'-d_m];  % Boundary operator
        k=CFL*h^2;                   % Time step
        disp('Projection')
    end
    max_itter=floor(t_1/k);

    P=I-HI*L'*((L*HI*L')\L);

    %Solution matrix
    A=P*(a*D1+b*D2)*P;

    V=zeros(m,1);           % Numerical solution

    x=linspace(x_l,x_r,m)';	% discrete x values
    
    %%% Initialize

    t=0.0;

    V=exp(-(6*x).^2);

    %%%%%%%%%%%%% RK4 time integration %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

    for nr_itter=1:max_itter

        w1=A*V;
        w2=A*(V+k/2*w1);
        w3=A*(V+k/2*w2);
        w4=A*(V+k*w3);

        V=V+k/6*(w1+2*w2+2*w3+w4);

        t=t+k;
        if mod(nr_itter,n_step)==0
            Plotta_1D_Scalar; % Plott the solution and generate a movie
        end

    end

    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%


figure(2);
plot(x,V,'LineWidth',1);
%plot(x,V(1:m,1),'r','LineWidth',1);
title(['Numerical solution at t = ',num2str(t_1)]);
xlabel('x');ylabel('v');
ax = gca;          % current axes
ax.FontSize = 16;





