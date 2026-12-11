%Q3: 1D Long-Range Ising model
rng(1);
%parameters
a_values = [0.8,1.3,1.7,2.5];%decay exponents to compare
N = 100; %number of spins
T_values =linspace(0.5,28,45); %temps being tested
burn_in = 1000; %burn in removes bias from starting point, i.e sweeps to ignore
num_samples = 5000; %sweeps recorded after burn in
mean_abs_mag = zeros(length(a_values),length(T_values)); %stores absolute mean values for each temp and a
idx = (1:N)';
dist_matrix =abs(idx -idx');
for a_idx = 1:length(a_values)
    a = a_values(a_idx');
    J = dist_matrix .^(-a);
    J(1:N+1:end) =0;
    for t = 1:length(T_values) %loops over temperatures and decay exponents
        T = T_values(t);
        spins = ones(N,1); %x0, the initial starting point (all spins up)
        mag_history = zeros(num_samples,1); %array to store magnetisation at each sweep.
        total_sweeps = burn_in +num_samples;
        for sweep = 1:total_sweeps %markov chain
            for step= 1:N %N attempts to flip a random spin
                i = randi(N); %q, the proposal for which magnet to spin
                %finds left and right neighbours.
                dE = 4*spins(i) * (spins' * J(:,i)); %change in energy from flipping i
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
        mean_abs_mag(a_idx,t) = mean(abs(mag_history));
    end
end
colours = [0.000 0.447 0.741; 0.850 0.325 0.098; 0.466 0.674 0.188; 0.494 0.184 0.556];
markers = {'o','s','^','d'};
figure("Color","w");
hold on;
for a_idx = 1:length(a_values)
    plot(T_values, mean_abs_mag(a_idx,:),"-","Marker",markers{a_idx},"Color",colours(a_idx,:),"LineWidth",2,"MarkerSize",7,"DisplayName",sprintf("a = %.1f",a_values(a_idx)));
end
hold off;
title(sprintf("1D Long-Range Ising Model (N=%d)",N))
xlabel("Temperature T")
ylabel("Mean of |\mu|")
ylim([0 1.05])
legend("Location","east")
grid on
box on
set(gca,"FontSize",16)