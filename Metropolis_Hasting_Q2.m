%Q2L 1D nearest-neighbour Ising Model

%parameters
hist_T = [0.5, 1.5, 3.5];
N = 100; %number of spins
T_values =linspace(0.2,4.5,30); %temps being tested
burn_in = 1000; %burn in removes bias from starting point, i.e sweeps to ignore
num_samples = 5000; %sweeps recorded after burn in

mean_abs_mag = zeros(size(T_values)); %stores absolute mean values for each temp


for t = 1:length(T_values) %loops over temperatures
    T = T_values(t);
    spins = randi([0,1],N,1)* 2-1; %x0, the initial starting point
    mag_history = zeros(num_samples,1); %array to store magnetisation at each sweep.
    total_sweeps = burn_in +num_samples;
    for sweep = 1:total_sweeps %markov chain
        for step= 1:N %N attempts to flip a random spin
            i = randi(N); %q, the proposal for which magnet to spin
            %finds left and right neighbours.
            if i ==1
                left =N;
            else
                left = i-1;
            end
            if i==N
                right =1;
            else
                right = i+1;
            end
            dE = 2*spins(i) *(spins(left) +spins(right)); %change in energy from flipping i
            if dE <= 0
                spins(i) = -spins(i); %always flip is lower energy
            elseif rand() < exp(-dE/T) %higher energy means accept with prob (-dE/T)
                spins(i) = -spins(i);
            end
        end
        if sweep > burn_in %don't record until burn_in is completed
            mag_history(sweep-burn_in)=mean(spins);
        end
    end

    mean_abs_mag(t) = mean(abs(mag_history));
end

%This section was written with Google Gemini- prompt "Provide Matlab code
%for the exact solution to a 1D ising model"
% Exact theoretical curve for finite N (periodic boundary conditions)
exact_abs_mag = zeros(size(T_values));

% Helper function for log(n choose r) to avoid overflow
log_nchoosek = @(n, r) gammaln(n + 1) - gammaln(r + 1) - gammaln(n - r + 1);

for t = 1:length(T_values)
    T = T_values(t);

    % Account for the 2 fully aligned ground states (m = 0 and m = N, k = 0)
    % Shift energy by +N (so ground state E_shifted = 0) to prevent exp(N/T) overflow at low T
    Z = 2; 
    weighted_mag = 2 * 1.0; % |mu| = 1 for both ground states

    for m = 1:(N - 1)
        abs_mu = abs(1 - 2*m/N);
        max_k = min(m, N - m);

        for k = 1:max_k
            % Number of microstates with m down-spins and 2k domain walls
            log_g = log(N / k) + log_nchoosek(m - 1, k - 1) + log_nchoosek(N - m - 1, k - 1);

            % Boltzmann weight relative to ground state (dE_total = 4*k)
            weight = exp(log_g - (4 * k) / T);

            Z = Z + weight;
            weighted_mag = weighted_mag + abs_mu * weight;
        end
    end

    exact_abs_mag(t) = weighted_mag / Z;
end
figure;
plot(T_values, exact_abs_mag, 'k-', 'LineWidth', 1.8, 'DisplayName', 'Exact Solution (N = 100)');
hold on;
plot(T_values, mean_abs_mag, 'bo', 'MarkerSize', 6, 'LineWidth', 1.2, 'DisplayName', 'Metropolis-Hastings');
hold off;
xlabel('Temperature (T)');
ylabel('Mean Absolute Magnetisation E[|\mu|]');
title('1D Nearest-Neighbour Ising Model (N = 100)');
legend('Location', 'best');
grid on;
figure;
for h = 1:length(hist_T)
    T = hist_T(h);
    spins = randi([0, 1], N, 1) * 2 - 1;
    mag_history = zeros(num_samples, 1);

    for sweep = 1:(burn_in + num_samples)
        for step = 1:N
            i = randi(N);
            if i == 1, left = N; else, left = i - 1; end
            if i == N, right = 1; else, right = i + 1; end

            dE = 2 * spins(i) * (spins(left) + spins(right));
            if dE <= 0 || rand() < exp(-dE / T)
                spins(i) = -spins(i);
            end
        end
        if sweep > burn_in
            mag_history(sweep - burn_in) = mean(spins);
        end
    end

    subplot(1, 3, h);
    histogram(mag_history, 25, 'Normalization', 'pdf');
    xlabel('Magnetisation (\mu)');
    ylabel('Probability Density');
    title(sprintf('T = %.1f', T));
    xlim([-1.1, 1.1]);
    grid on;
end