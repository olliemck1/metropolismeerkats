[target_distri, proposed_distri, symmetric, q, x0, N] = start_data;
% get the start data 

samples = zeros(N,1);
samples(1) = x0;
% initialise the samples vector with the first element as x0

for i = 2:N
    % Generate N-1 samples (first one was the initial value)

    current_sample = samples(i-1);
    potential_sample = proposed_distri(current_sample);
    %set the current and proposed samples

    if (symmetric == true)
        alpha = target_distri(potential_sample) / target_distri(current_sample);
        % NOTE: this simplified formula only works if the proposed distribution is symmetric
    else
        alpha = (target_distri(potential_sample) * q(current_sample, potential_sample)) / (target_distri(current_sample) * q(potential_sample, current_sample));
    end
    % calculate alpha


    if (alpha > 1)
        alpha = 1;
    end
    % Alpha is a probability, and so is bounded above by 1. This acts the same way as taking the minimum between 1 and the formula.

    random_acceptance_lvl = rand;
    if (alpha >= random_acceptance_lvl && potential_sample >= 0 && potential_sample <= 1)
        samples(i) = potential_sample;
    else
        samples(i) = current_sample;
    end
    % Set a random acceptance level (between 0 and 1), and use that to
    % decide whether to stay or move in the Markov chain.
    % This is how you "accept with probability alpha"
    % Also check whether the potential sample is between 0 and 1, as that
    % is the restriction in the question
    
end

figure;
plot(1:N, samples, '.'); % Remove the last parameter if you want to see the connecting lines
xlabel('Iteration');
ylabel('Sample value');
title('Markov Chain');
ylim([0 1]);
% Make the plot of the sample values against their corresponding iterations


x = linspace(0, 1, 2000);
% 1000 x values between 0 and 1

y = zeros(length(x), 1);
for i = 1:length(x)
    y(i) = target_distri(x(i));
    % Calculate target density
end
rough_area = trapz(x, y);
y = y / rough_area;
% Set the area under the PDF equal to 1 (account for proportionality)

figure;
histogram(samples, 50, 'Normalization', 'pdf');
hold on;
% Initialise the histogram of the samples

plot(x, y, 'r', 'LineWidth', 2);
% Plot target distribution

xlabel('x');
ylabel('Density');
title('MH Samples and Target Density');
legend('Sample histogram', 'Target density');

hold off;
