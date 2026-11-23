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
    if any(abs(T-hist_T)<1e-6)
        hist_samples(:,hist_col)=mag_history;
        hist_col = hist_col+1;
    end
end

figure;
plot(T_values,mean_abs_mag,"o-")
xlabel("Temperature")
ylabel("Mean Absolute Magnetization")
title("Nearest-Neighbour Ising Model")
grid on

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