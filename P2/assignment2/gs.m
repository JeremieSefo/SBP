function x = gs(A,b,x0,tol,maxit)
U = triu(A, 1);
d = diag(A);
D = diag(d);
L = tril(A, -1);

x = x0;
error = norm(A*x0 - b)/norm(b);
nit = 0;
while error > tol
    if nit > maxit
        disp("Max iterations reached! Exiting")
        break
    end

    xn = (L + D) \ (b - U*x);
    x = xn;
    nit = nit + 1;

    error = norm(A*x0 - b)/norm(b);
end
end

