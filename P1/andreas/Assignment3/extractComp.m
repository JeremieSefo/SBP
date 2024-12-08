function [v1 v2 v3] = extractComp(V,N)

v1 = V(1:N);
v2 = V(N+1:2*N);
v3 = V(2*N + 1:3*N);

end