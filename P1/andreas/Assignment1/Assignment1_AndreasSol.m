close all
clear all

% Parameters
x_l=-1;x_r=1;               % The boundaries of the domain
Len = x_r - x_l;
t_1=1.8;                     % End time
CFL=0.05;                    % CFL number limit at 0.74
    
rho = 1;
c = 1;
beta = 0;

al = c;
ar = -c;
rr = 0.1;

% Choose discretisation and BC
order = 6;
opType = 'Central'; % Central or Upwind
BC = 'characteristic'; % dirichlet or characteristic
   
theta1 = @(x,t) exp(-((x-t)/rr).^2);
theta2 = @(x,t) -exp(-((x+t)/rr).^2);


mVec=[101 201 401 601 801];                      % Number of gridpoints
N = length(mVec);

err = zeros(length(mVec),1);
q = zeros(length(mVec)-1,1);

for i = 1:N
    m = mVec(i);
    n=2*m;
    h=(x_r-x_l)/(m-1);          % Grid step
    
    A = [0,1;1 0];
    C = [1/(rho*c^2), 0; 0, rho];
    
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
            C = kron(C,I);
            disp(C)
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
            C = kron(C,I);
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

    % % Task 3: Plot eigenvalue spectrum of M
    % figure(1)
    % lambda = eig(h.*M);
    % plot(real(lambda),imag(lambda),'*','MarkerSize',8);
    % title('Eigenvalues to h\cdot M, m=51, 7th order upwind SBP')
    % xlabel('\Re(h\cdotB)');
    % ylabel('\Im(h\cdotB)');
    % grid on;
    % ax = gca;          % current axes
    % ax.FontSize = 16;
    
    % maxEig = max(abs(lambda));
    % disp(['The spectral radius of hM is: ',num2str(maxEig)])
    
    M = sparse(M);
    
    % Task 4: Plot solution
    V=zeros(n,1);           % Numerical solution
    Van = zeros(n,1);       % Analytic solution
    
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
        plot(x,V(m+1:end),'r','LineWidth',1);
        title(['Numerical solution at t = ',num2str(t_1)]);
        legend('p','v')
        xlabel('x');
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
        % pause(1e-12)
        % plotSol(x,V,m,t);
    end
    Van(1:m) = theta2(x,Len-t) - theta1(x,Len-t);
    Van(m+1:end) = theta1(x,Len-t) + theta2(x,Len-t);

    err(i) = sqrt(h)*norm(Van - V);
    if i > 1
        q(i-1) = log10(err(i)/err(i-1))/log10(h/h_old);
    end

    h_old = h;

    if i == N
        figure(3);
        plot(x,V(1:m),'LineWidth',1);
        hold on
        plot(x,V(m+1:end),'r--','LineWidth',1);
        title(['Numerical solution at t = ',num2str(t_1)]);
        legend('p','v')
        xlabel('x');
        ax = gca;          % current axes
        ax.FontSize = 16;
    end
end