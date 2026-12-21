mu = 2.25;
toll = 1e-6;
n_itmax = 1000;
k = 1;
iter=zeros(50,1);
for N = 2:2:100
    X = gallery('lehmer', N);
    D = diag(1:N);
    A = X \ D * X;
    x0=ones(N,1)/sqrt(N);
    [ ~, ~,n_it, ~, ~] = potenzeinv_shift(A, mu, n_itmax, toll, x0);
    iter(k) = n_it;
    k = k + 1;
end
N_vec = 2:2:100;
figure;
semilogy(N_vec, iter, '-o', 'LineWidth', 1.5, 'MarkerSize', 4)
xlabel('N');
ylabel('Numero di iterazioni');
title('Iterazioni del metodo delle potenze inverse con shift su A');