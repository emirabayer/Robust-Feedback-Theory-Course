%% q1a
w = logspace(-2, 4, 500);
s = 1j*w;

% nominal
P = 2 ./ (s.^2 - 2*s + 2);

h_vals = linspace(0, 1, 5);
a_vals = linspace(1.5, 2.5, 5);
b_vals = linspace(2, 3, 5);
c_vals = linspace(0, 0.1, 5);

figure;
hold on;

max_delta = zeros(size(w));

% loop through every possible combination of the varying parameters
for h = h_vals
    for a = a_vals
        for b = b_vals
            for c = c_vals
                P_delta = (2.*exp(-h.*s).*(c.*s + 1)) ./ (s.^2 - a.*s + b);
                delta = P_delta - P;
                plot(w, abs(delta), 'blue');
                max_delta = max(max_delta, abs(delta));
            end
        end
    end
end

K = 0.4;
a = 0.24;
b = 1.72;
c = 1.72;

W_s = K * (s/a + 1) ./ ( (s/b + 1) .* (s/c + 1) );

p1= plot(w, max_delta, 'r', 'LineWidth', 1);
p2= plot(w, abs(W_s), 'k--', 'LineWidth', 1);

set(gca, 'XScale', 'log');
set(gca, 'YScale', 'log');

title('Magnitude of Additive Uncertainty and W(s)');
xlabel('Frequency (rad/s)');
ylabel('Magnitude');
legend([p1 p2], 'Envelope of |\Delta(j\omega)|', '|W(s)|');
grid on;
hold off;


%% q1b

s = tf('s');
P_o = 2 / (s^2 - 2*s + 2);

Kd_vec = 1.37 : 0.01 : 20;
DM_vec = zeros(size(Kd_vec));

for i = 1:length(Kd_vec)
    Kd = Kd_vec(i);
    C_pid = (Kd * (s^2 + 2*s + 2)) / s;
    G = P_o * C_pid;

    margins = allmargin(G);

    DM_vec(i) = margins.DelayMargin(1);
end

[max_DM, idx] = max(DM_vec);

optimal_Kd = Kd_vec(idx);

fprintf('Optimal Kd for maximum delay margin: %.2f\n', optimal_Kd);
fprintf('Maximum achievable Delay Margin (DM): %.4f seconds\n\n\n', max_DM);


figure;
plot(Kd_vec, DM_vec, 'b-', 'LineWidth', 2);
hold on;
plot(optimal_Kd, max_DM, 'r*', 'MarkerSize', 12, 'LineWidth', 2);
hold off;
title('Delay Margin - Controller Gain K_d', 'FontSize', 14);
xlabel('Controller Gain, K_d', 'FontSize', 12);
ylabel('Delay Margin (seconds)', 'FontSize', 12);
legend('Delay Margin', 'Maximum DM', 'Location', 'best');
grid on;
set(gca, 'FontSize', 11);


%% q2

k_initial = linspace(0.1, 3.0, 300);
beta_initial = zeros(size(k_initial));
beta_step1 = 0.05;

for i = 1:length(k_initial)
    k = k_initial(i);
    beta = 4.0;
    isStable = true;

    while isStable
        a1_upper = beta + k;
        
        % kharitonov polys
        p2 = [0.1, a1_upper, (95 - 49.8*k), (-200 + 700*k), (750 + 3100*k), (2400*k)];
        p3 = [0.01, a1_upper, (150 - 8*k), (-200 + 700*k), (250 + 2500*k), (2400*k)];
        
        if any(real(roots(p2)) >= 0) || any(real(roots(p3)) >= 0)
            isStable = false;
        else
            beta = beta + beta_step1;
        end
    end
    beta_initial(i) = beta - beta_step1; % store the last stable value
end

% search
k_final = linspace(0.2, 2.0, 150);
beta_results_a = zeros(size(k_final));
beta_results_b = zeros(size(k_final));
beta_step2 = 0.005;

q_bounds = [0.1, 1; -50, -10; 800, 950; 900, 1200];
r_bounds_base = [0.01, 0.1; 4, NaN; 95, 150; -200, -100; 250, 750];

for i = 1:length(k_final)
    k = k_final(i);

    beta = 4.0;
    isStable = true;
    while isStable && beta < 50 % safety limit
        a1_upper = beta + k;
        p2 = [0.1, a1_upper, (95 - 49.8*k), (-200 + 700*k), (750 + 3100*k), (2400*k)];
        p3 = [0.01, a1_upper, (150 - 8*k), (-200 + 700*k), (250 + 2500*k), (2400*k)];
        
        if any(real(roots(p2)) >= 0) || any(real(roots(p3)) >= 0)
            isStable = false;
        else
            beta = beta + beta_step2;
        end
    end
    beta_results_a(i) = beta - beta_step2;
    
    % partb
    beta_limit = inf;
    
    N1 = [q_bounds(1,2), q_bounds(2,2), q_bounds(3,1), q_bounds(4,1)];
    N2 = [q_bounds(1,1), q_bounds(2,1), q_bounds(3,2), q_bounds(4,2)];
    N3 = [q_bounds(1,2), q_bounds(2,1), q_bounds(3,1), q_bounds(4,2)];
    N4 = [q_bounds(1,1), q_bounds(2,2), q_bounds(3,2), q_bounds(4,1)];
    N_sets = {N1, N2, N3, N4};
    
    for n_idx = 1:4
        for d_idx = [1, 3] % only check the 8 plants dependent on beta
            beta_plant = 4.0;
            isPlantStable = true;
            
            while isPlantStable && beta_plant < 50
                r_bounds = r_bounds_base;
                r_bounds(2,2) = beta_plant;
                
                if d_idx == 1
                    D = [r_bounds(1,1), r_bounds(2,2), r_bounds(3,2), r_bounds(4,1), r_bounds(5,1)]; % D1
                else
                    D = [r_bounds(1,2), r_bounds(2,2), r_bounds(3,1), r_bounds(4,1), r_bounds(5,2)]; % D3
                end
                
                char_poly = conv([1,0], D) + [0, k * conv([1,2], N_sets{n_idx})];
                
                if any(real(roots(char_poly)) >= 0)
                    isPlantStable = false;
                else
                    beta_plant = beta_plant + beta_step2;
                end
            end
            
            current_beta_limit = beta_plant - beta_step2;
            
            if current_beta_limit < beta_limit
                beta_limit = current_beta_limit;
            end
        end
    end
    beta_results_b(i) = beta_limit;
end


[max_beta_a, idx_a] = max(beta_results_a);
optimal_k_a = k_final(idx_a);

[max_beta_b, idx_b] = max(beta_results_b);
optimal_k_b = k_final(idx_b);

fprintf('part a result\n');
fprintf('best K = %.4f, max beta = %.4f\n\n', optimal_k_a, max_beta_a);

fprintf('part b result\n');
fprintf('best K = %.4f, max beta = %.4f\n\n', optimal_k_b, max_beta_b);

figure;
hold on;
plot(k_final, beta_results_a, 'r--', 'LineWidth', 2);
plot(k_final, beta_results_b, 'b-', 'LineWidth', 2);
plot(optimal_k_a, max_beta_a, 'ro', 'MarkerSize', 8, 'MarkerFaceColor', 'r');
plot(optimal_k_b, max_beta_b, 'bs', 'MarkerSize', 8, 'MarkerFaceColor', 'b');
title('Maximum Allowable \beta - K');
xlabel('Controller Gain K');
ylabel('Maximum Allowable \beta');
legend('Part a', 'Part b', 'Optimal (a)', 'Optimal (b)');
grid on;
ylim([4, max(beta_results_b(isfinite(beta_results_b))) * 1.1]);
hold off;