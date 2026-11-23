function [target_distri, proposed_distri, symmetric, q, x0, N] = start_data
target_distri = @(x) exp(-5*(x-0.5)^2) * cos(3*pi*x) + 1; % Actual distribution that we aim to take samples of
proposed_distri = @(x) x + (0.1) * randn; % Here I used a random walk, and you can change the value 
                                          % in the brackets to control the step size
symmetric = true; % Is the proposed distribution symmetric?
if (symmetric == false)
    q = @(current, next)[]; % We only need to define this density for non-symmetric proposals
else
    q = 0; % Just so there is a value for q
end

x0 = 0.5; % Starting point
N = 50000; % Number of samples
end
