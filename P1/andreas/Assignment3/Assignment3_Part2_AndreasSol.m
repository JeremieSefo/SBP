close all
clear all

% Parameters
x_l=-4;x_r=4;                   % The boundaries of the domain
y_l=-4;y_r=4;
x0 = [-2.2,-2;2,2.2];   % Medium 2
y0 = [-2.2,-2;2,2.2];

t_1=5;      % End time
CFL=0.05;   % CFL number limit at 0.74

% Medium 1
rho1 = 1;
c1 = 1;
beta1 = 0;

% Medium 2
rho2 = 2;
c2 = 2;
beta2 = 20;

% Choose discretisation and BC
order = 7;
BC = 'dirichlet'; % dirichlet or characteristic
   
pInit = @(x,y) exp(-10*(x.^2 + y.^2));

m=200;                      % Number of gridpoints

n=m*m*3;
h=(x_r-x_l)/(m-1);          % Grid step

Imx=speye(m);
Imy=speye(m);
I = speye(m*m);
I3 = eye(3);
Z = zeros(m*m);
e1 = [1,0,0];
e2 = [0,1,0];
e3 = [0,0,1];

V=zeros(n,1);           % Numerical solution

x = linspace(x_l,x_r,m)';	% discrete x values
y = linspace(y_l,y_r,m)';
[X,Y] = meshgrid(x,y);

x = reshape(X,m*m,1);
y = reshape(Y,m*m,1);

k=CFL*h;                % Time step 
max_itter=ceil(t_1/k);
if order == 5
    SBP5_Upwind;
elseif order == 7
    SBP7_Upwind;
elseif order == 9
    SBP9_Upwind;
else
    error('No available operator of with this order')
end

% Indices for medium 2

cond1 = (x >= x0(1,1) & x <= x0(1,2));
cond2 = (x >= x0(2,1) & x <= x0(2,2));
cond3 = (y >= y0(1,1) & y <= y0(1,2));
cond4 = (y >= y0(2,1) & y <= y0(2,2));
id = unique(find( (cond1 & y >= y0(1,1) & y <= y0(2,2)) | (cond2 & y >= y0(1,1) & y <= y0(2,2)) ...
            | (cond3 & x >= x0(1,1) & x <= x0(2,2)) | (cond4 & x >= x0(1,1) & x <= x0(2,2)) ));

rho = rho1.*ones(m*m,1);
c = c1.*ones(m*m,1);
beta = beta1.*ones(m*m,1);

rho(id) = rho2;
c(id) = c2;
beta(id) = beta2;

Dx = [sparse(Z), sparse(kron(Dp,Imy)), sparse(Z); ...
      sparse(kron(Dm,Imy)), sparse(Z), sparse(Z); ...
      sparse(Z),            sparse(Z), sparse(Z)];
Dy = [sparse(Z), sparse(Z), sparse(kron(Imx,Dp)); ...
      sparse(Z),            sparse(Z), sparse(Z); ...
      sparse(kron(Imx,Dm)), sparse(Z), sparse(Z)];
D = [sparse(diag(beta)),    sparse(Z), sparse(Z); ...
     sparse(Z),       sparse(Z), sparse(Z); ...
     sparse(Z),       sparse(Z), sparse(Z)];
CI = [sparse(diag(rho.*c.^2)), sparse(Z), sparse(Z); ...
      sparse(Z), sparse(diag(rho.^-1)), sparse(Z); ...
      sparse(Z), sparse(Z), sparse(diag(rho.^-1))];

% Construct the projection operator
e_W = kron(e_1,Imy); e_E = kron(e_m,Imy);
e_S = kron(Imx,e_1); e_N = kron(Imx,e_m);

L=sparse([kron(e2,e_W');kron(e2,e_E');kron(e3,e_S');kron(e3,e_N')]);  % Boundary operator homogeneous dirichlet

H_Omega = sparse((kron(H,Imy)*kron(Imx,H)));

HII = CI*kron(I3,inv(H_Omega));

P=kron(I3,I)-HII*L'*((L*HII*L')\L);

%Solution matrix 
M=-P*CI*(Dx + Dy + D)*P;

% Task 3: Plot eigenvalue spectrum of M
% figure(1)
% lambda = eig(h.*full(M));
% plot(real(lambda),imag(lambda),'*','MarkerSize',8);
% title('Eigenvalues to h\cdot M, m=51, 7th order upwind SBP')
% xlabel('\Re(h\cdotB)');
% ylabel('\Im(h\cdotB)');
% grid on;
% ax = gca;          % current axes
% ax.FontSize = 16;

% maxEig = max(abs(lambda));
% disp(['The spectral radius of hM is: ',num2str(maxEig)])

% clear CI D HII P L Dx Dy Z e_N e_N e_E e_S

% Task 4: Plot solution
%%% Initial Conditions and analytic solution

t=0.0;

V(1:m*m) = pInit(x,y);

% [p, v, w] = extractComp(V,m*m);
% P = reshape(p,m,m);
% U = reshape(v,m,m);
% W = reshape(w,m,m);

% figure();
% surf(X,Y,P)
% title('Numerical solution for p at t = 0');
% colorbar
% figure();
% surf(X,Y,U)
% title('Numerical solution for v at t = 0');
% colorbar
% figure();
% surf(X,Y,W)
% title('Numerical solution for w at t = 0');
% colorbar


% RK4 iterations
for nr_itter=1:max_itter
    
    k1 = M*V;
    k2 = M*(V+k/2*k1);
    k3 = M*(V+k/2*k2);
    k4 = M*(V+k*k3);
    
    V=V+k/6*(k1+2*k2+2*k3+k4);
    
    t=t+k;
    % pause(1e-16)
    % surf(X,Y,reshape(V(1:m*m,1),m,m),'EdgeColor','none')
    % zlim([-1 1])
    % title(['Numerical solution, p at t = ',num2str(t)]);colorbar
    % axis equal
end

[p, v, w] = extractComp(V,m*m);
P = reshape(p,m,m);
U = reshape(v,m,m);
W = reshape(w,m,m);

figure();
surf(X,Y,P,'EdgeColor','none')
title(['Numerical solution, p at t = ',num2str(t_1)]);colorbar
axis equal
figure();
surf(X,Y,U,'EdgeColor','none')
title(['Numerical solution, v at t = ',num2str(t_1)]);colorbar
axis equal
figure();
surf(X,Y,W,'EdgeColor','none')
title(['Numerical solution, w at t = ',num2str(t_1)]);colorbar
axis equal