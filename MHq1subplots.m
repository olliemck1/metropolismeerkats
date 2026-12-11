[target_distri, proposed_distri, symmetric, q, x0, N_values] = start_data2;
% Get the start data


% Calculate the normalised target density
x = linspace(0, 1, 2000);
y = zeros(length(x), 1);
for i = 1:length(x)
    y(i) = target_distri(x(i));
end
rough_area = trapz(x, y);
y = y / rough_area;
% Set the area under the PDF equal to 1

% Run separate Metropolis-Hastings simulations
figure(1);
set(gcf, 'Position', [100, 100, 1200, 360]);
for j = 1:length(N_values)
    N = N_values(j);
    % Select the number of samples for this simulation

    samples = zeros(N,1);
    samples(1) = x0;
    % Initialise the samples vector with the first element as x0

    for i = 2:N
        current_sample = samples(i-1);
        potential_sample = proposed_distri(current_sample);
        % Set the current and proposed samples

        if (symmetric == true)
            alpha = target_distri(potential_sample) / target_distri(current_sample);
        else
            alpha = (target_distri(potential_sample) * q(current_sample, potential_sample)) / ...
                    (target_distri(current_sample) * q(potential_sample, current_sample));
        end
        % Calculate alpha
        % NOTE: the simplified formula only works if the proposal is symmetric
        if (alpha > 1)
            alpha = 1;
        end
        % Alpha is a probability, and so is bounded above by 1

        random_acceptance_lvl = rand;
        if (alpha >= random_acceptance_lvl && potential_sample >= 0 && potential_sample <= 1)
            samples(i) = potential_sample;
        else
            samples(i) = current_sample;
        end
        % Accept or reject the proposed sample
    end


    % Plot histogram for this simulation


    figure(1);

    subplot(1, 3, j);

    histogram(samples, 50, ...
        'Normalization', 'pdf', ...
        'FaceAlpha', 0.5);

    hold on;
    plot(x, y, 'r', 'LineWidth', 2);
    xlabel('x', 'FontSize', 14);
    ylabel('Density', 'FontSize', 14);
    title(['n = ', num2str(N)], 'FontSize', 16);
    legend('Sample histogram', 'Target density', 'FontSize', 12);
    set(gca, 'FontSize', 12);
    xlim([0 1]);
    ylim([0 2.5]);
    hold off;

    % Plot Markov chain for N = 100000
    if N == 100000
        figure(2);
        set(gcf, 'Position', [100, 100, 900, 300]);
        plot(1:N, samples);
        xlabel('Iteration', 'FontSize', 16);
        ylabel('Sample value', 'FontSize', 16);
        title(['Markov Chain for n = ', num2str(N)], 'FontSize', 18);
        set(gca, 'FontSize', 14);
        ylim([0 1]);

    end

end
figure(1);
sgtitle('MH Samples Versus True Normalised PDF', 'FontSize', 16, ...
    'FontWeight', 'bold', ...
    'FontName', 'Arial');
disp("FINISHED")
