close all
clear all

% Parameters
x_l = -4; x_r = 6;              % The boundaries of the domain
Len = x_r - x_l;
x01 = [1,1.2]; x02 = [1.8,2];   % Medium 2
t_1 = 5;                        % End time
CFL = .05;                     % CFL number limit at 0.74

% MEDIUM 1
rho1 = 1;
c1 = 1;
beta1 = 0;

% MEDIUM 2
rho2 = 2;
c2 = 2;
beta2 = 10;

al = c1;    % Defined based on position of media
ar = -c1;   % Defined based on position of media
rr = 0.1;

% Choose discretisation and BC
order = 7;
opType = 'Upwind'; % Central or Upwind
BC = 'characteristic'; % dirichlet or characteristic
   
theta1 = @(x,t) exp(-((x-t)/rr).^2);
theta2 = @(x,t) -exp(-((x+t)/rr).^2);

mVec=[1001];                      % Number of gridpoints
N = length(mVec);

for i = 1:N
    m = mVec(i);
    n=2*m;
    h=(x_r-x_l)/(m-1);          % Grid step
    
    A = [0,1;1 0];
    
    % Both mediums

    % Different C,D matrix coefficients for media
    x01_idx = floor((m-1)*(((x01(1)-x_l)/Len)):(m-1)*(((x01(2)-x_l)/Len)))+1;
    x02_idx = floor((m-1)*(((x02(1)-x_l)/Len)):(m-1)*(((x02(2)-x_l)/Len)))+1;
    
    rho = ones(m,1).*rho1; 
    rho(x01_idx) = rho2; 
    rho(x02_idx) = rho2; 
    c = ones(m,1).*c1; 
    c(x01_idx) = c2; 
    c(x02_idx) = c2; 
    beta = ones(m,1).*beta1; 
    beta(x01_idx) = beta2; 
    beta(x02_idx) = beta2; 

    I2=eye(2);
    I=eye(m);
    e1=[1 0];
    e2=[0 1];
    
    k=CFL*h;                % Time step 
    max_itter=ceil(t_1/k);
    switch opType
        case 'Central'
            if order == 2
                SBP2;
            elseif order == 4
                SBP4;
            elseif order == 6
                SBP6;
            else
                error('No available operator of with this order')
            end
            Dx = kron(A,D1);
            D = [beta.*I, zeros(m); ...
                 zeros(m), zeros(m)];
            C = [diag(1./(rho.*c.^2)), zeros(m); zeros(m), diag(rho)];
        case 'Upwind'
            if order == 5
                SBP5_Upwind;
            elseif order == 7
                SBP7_Upwind;
            elseif order == 9
                SBP9_Upwind;
            else
                error('No available operator of with this order')
            end
            Dx = [zeros(m), Dp; ...
                  Dm, zeros(m)];
            D = [beta.*I, zeros(m); ...
                 zeros(m), zeros(m)];
            C = [diag(1./(rho.*c.^2)), zeros(m); zeros(m), diag(rho)];
    end
    
    % Construct the projection operator
    
    switch BC
        case 'dirichlet'
            L=[kron(e1,e_1');kron(e1,e_m')];  % Boundary operator homogeneous dirichlet
        case 'characteristic'
            L=[kron(e1+al*e2,e_1');kron(e1+ar*e2,e_m')];  % Boundary operator characteristic
    end
    
    HII = inv(C)*kron(I2,HI);
    
    P=kron(I2,I)-HII*L'*((L*HII*L')\L);
    
    %Solution matrix 
    M=-P*inv(C)*(Dx + D)*P;

    % Task 3: Plot eigenvalue spectrum of M
    % figure(1)
    % lambda = eig(h.*M);
    % plot(real(lambda),imag(lambda),'*','MarkerSize',8);
    % title(['Eigenvalues to h\cdot M, m=',int2str(m),', 7th order upwind SBP'])
    % xlabel('\Re(h\cdotB)');
    % ylabel('\Im(h\cdotB)');
    % grid on;
    % ax = gca;          % current axes
    % ax.FontSize = 16;
    % 
    % maxEig = max(abs(lambda));
    % disp(['The spectral radius of hM is: ',num2str(maxEig)])

    M = sparse(M);

    % Task 4: Plot solution
    V=zeros(n,1);           % Numerical solution

    x=linspace(x_l,x_r,m)';	% discrete x values
    
    %%% Initial Conditions and analytic solution
    
    t=0.0;
    
    V(1:m) = theta1(x,t) - theta2(x,t);
    V(m+1:end) = theta1(x,t) + theta2(x,t);
    
    % Plot initial data
    if i == N
        figure(2);
        plot(x,V(1:m),'LineWidth',1);
        hold on
        plot(x,V(m+1:end),'r--','LineWidth',1);
        title(['Numerical solution at t = 0']);
        legend('p','v')
        xlabel('x');
        ylim([-2 2])
        ax = gca;          % current axes
        ax.FontSize = 16;
        hold off
    end
    
    % RK4 iterations
    for nr_itter=1:max_itter
        
        k1 = M*V;
        k2 = M*(V+k/2*k1);
        k3 = M*(V+k/2*k2);
        k4 = M*(V+k*k3);
        
        V=V+k/6*(k1+2*k2+2*k3+k4);
        
        t=t+k;
        % pause(1e-16)
        % plotSol(x,V,m,t);
    end

    if i == N
        figure(3);
        plot(x,V(1:m),'LineWidth',1);
        hold on
        plot(x,V(m+1:end),'r--','LineWidth',1);
        title(['Numerical solution at t = ',num2str(t_1)]);
        legend('p','v')
        xlabel('x');
        ylim([-2 2])
        ax = gca;          % current axes
        ax.FontSize = 16;
        saveas(gcf,['Part2_',opType,int2str(order),'_t',num2str(t_1),'_m',int2str(m),'_beta',num2str(beta2),'.png'])
    end
end