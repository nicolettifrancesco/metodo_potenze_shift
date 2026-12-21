lambda_A = zeros(50, 1);
lambda_B = zeros(50, 1);
x_A=zeros(2,50);
x_B=zeros(2,50);
mu = 2.25;
toll = 1e-6;
n_itmax = 1000;
k = 1;
for N = 2:2:100
    X = gallery('lehmer', N);
    D = diag(1:N);
    A = X \ D * X;
    Y = [gallery('lehmer', 2), zeros(2, N-2); zeros(N-2, 2), gallery('lehmer', N-2)];
    D = diag(1:N);
    B = Y \ D * Y;
    x0 = [zeros(2, 1); ones(N-2, 1) / sqrt(N-2)];
    [lambda_a, xA, ~, ~, ~] = potenzeinv_shift(A, mu, n_itmax, toll, x0);
    lambda_A(k) = lambda_a;
    x_A(1:2,k)=xA(1:2);
    [lambda_b, xB, ~, ~, ~] = potenzeinv_shift(B, mu, n_itmax, toll, x0);
    lambda_B(k) = lambda_b;
    x_B(1:2,k) = xB(1:2);
    k = k + 1;
end
disp(lambda_A')
disp(lambda_B')
disp(x_A)
disp(x_B)
