function [lambda, x, n_it, v_residuo, flag] = potenzeinv_shift(A, mu, n_itmax, toll, x0)
y=x0/norm(x0);
n_it=0;
res=10;
n=size(A,1);
M=A-mu*eye(n);
flag=1;
v_residuo_probabile=zeros(n_itmax,1);
while n_it<n_itmax && res >toll
    x=y/norm(y);
    y=M\x;
    sigma=y'*x;
    res=norm(sigma*M*x-x)/abs(sigma);
    n_it=n_it+1;
    v_residuo_probabile(n_it)=res;
end
if n_it==n_itmax
    flag = 0;
    lambda = NaN;
    x = [];
    v_residuo = v_residuo_probabile(1:n_it);
    warning("il metodo non converge");
else
    lambda=mu+1/sigma;
    v_residuo=zeros(n_it,1);
    v_residuo(1:n_it)=v_residuo_probabile(1:n_it);
end