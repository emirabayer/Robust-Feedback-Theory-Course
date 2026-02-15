clc;
clear;
close all;

%% problem 1

% 1a
fprintf('Problem 1a\n');
P = tf(2*[1,1], [1,-2,2], 'InputDelay', 0.06);
C0 = tf([1,2], [1,0]);
G0 = P*C0;

% finding Kmin and Kmax
stabG0 = allmargin(G0);
Kmin = stabG0.GainMargin(1);
Kmax = stabG0.GainMargin(2);
fprintf('Allowable range, K is in (%.4f, %.4f)\n\n', Kmin, Kmax);

% 1b
fprintf('Problem 1b\n');
K_vec = linspace(Kmin, Kmax, 200);
GM_o = zeros(1, 200); PM = zeros(1, 200); DM = zeros(1, 200);

% loop to calculate margins
for i = 1:200
    k = K_vec(i);
    StabG = allmargin(k * G0);
    GM_o(i) = min(Kmax/k, k/Kmin);
    PM(i) = StabG.PhaseMargin;
    DM(i) = StabG.DelayMargin;
end

[max_GMo, idx_GMo] = max(GM_o); K_opt_GMo = K_vec(idx_GMo);
[max_PM, idx_PM] = max(PM);     K_opt_PM = K_vec(idx_PM);
[max_DM, idx_DM] = max(DM);     K_opt_DM = K_vec(idx_DM);

fprintf('K for max GM_o: %.4f (GM_o = %.4f)\n', K_opt_GMo, max_GMo);
fprintf('K for max PM:   %.4f (PM = %.4f deg)\n', K_opt_PM, max_PM);
fprintf('K for max DM:   %.4f (DM = %.4f s)\n\n', K_opt_DM, max_DM);

figure('Name', '1b');
subplot(3,1,1); plot(K_vec, GM_o); grid on; title('True Gain Margin GM_o(K)');
subplot(3,1,2); plot(K_vec, PM); grid on; title('Phase Margin PM(K)'); ylabel('Degrees');
subplot(3,1,3); plot(K_vec, DM); grid on; title('Delay Margin DM(K)'); xlabel('Gain K');

% 1c

% Calculate closed-loop transfer functions T(s)
T_GMo = feedback(K_opt_GMo * G0, 1);
T_PM  = feedback(K_opt_PM  * G0, 1);
T_DM  = feedback(K_opt_DM  * G0, 1);

% Plot the step responses
figure('Name', '1c');
hold on;
step(T_GMo, 'r--');
step(T_PM,  'b-');
step(T_DM,  'g:');
hold off;
grid on;
title('Step Responses for Optimal K Values');
xlabel('Time'); ylabel('Amplitude');
legend(...
    sprintf('K = %.3f (max GM_o)', K_opt_GMo),...
    sprintf('K = %.3f (max PM)', K_opt_PM),...
    sprintf('K = %.3f (max DM)', K_opt_DM),...
    'Location', 'best');


%% problem 2

% P, C0, G0, Kmin, Kmax, K_vec are from q1
Wm = tf(0.1*conv([10,1],[1/100,1]),[2,1]);
Wr = tf(1, [1,0]);
om = logspace(-3, 3, 2000);

alpha_vec = zeros(1, 200); % 2a
gamma_p_vec = zeros(1, 200); % 2b

for i = 1:length(K_vec)
    k_val = K_vec(i);
    WmT_mags = zeros(1, 2000); % 2a
    WrS_mags = zeros(1, 2000); % 2b
    
    for j = 1:length(om)
        s = 1i*om(j);
        G0_val = evalfr(G0, s);
        S_val = 1 / (1 + k_val * G0_val);
        T_val = 1 - S_val;
        
        WmT_mags(j) = abs(evalfr(Wm, s) * T_val);
        WrS_mags(j) = abs(evalfr(Wr, s) * S_val);
    end
    
    alpha_vec(i) = 1 / max(WmT_mags);
    gamma_p_vec(i) = max(WrS_mags);
end

% getting the optimal constant values
[alpha_o, idx_a] = max(alpha_vec);
[gamma_p_o, idx_b] = min(gamma_p_vec);
K_opt_a = K_vec(idx_a);
K_opt_b = K_vec(idx_b);

fprintf('Problem 2a\n');
fprintf('Best K = %.4f, largest alpha_o = %.4f\n\n', K_opt_a, alpha_o);
fprintf('Problem 2b\n');
fprintf('Best K = %.4f, smallest gamma_p_o = %.4f\n\n', K_opt_b, gamma_p_o);



% 2c, 2d, 2e
W1 = Wr / (4 * gamma_p_o);
W2 = (alpha_o / 2) * Wm;

gamma_rp_vec = zeros(1, 200); % 2c
gamma_vec = zeros(1, 200);    % 2d
beta_vec = zeros(1, 200);     % 2e

for i = 1:length(K_vec)
    k_val = K_vec(i);
    
    % mags for this K value
    c_mags = zeros(1, 2000);
    d_mags_sq = zeros(1, 2000);
    e_mags = zeros(1, 2000);
    
    for j = 1:length(om)
        s = 1i*om(j);
        G0_val = evalfr(G0, s);
        S_val = 1 / (1 + k_val * G0_val);
        T_val = 1 - S_val;
        
        mag_W1_S = abs(evalfr(W1, s) * S_val);
        mag_W2_T = abs(evalfr(W2, s) * T_val);
        
        % 2c |W1*S| + |W2*T|
        c_mags(j) = mag_W1_S + mag_W2_T;
        
        % 2d |W1*S|^2 +|W2*T|^2
        d_mags_sq(j) = mag_W1_S^2 + mag_W2_T^2;
        
        % 2e beta_o = min_K [max_w |WrS| / (1 -|W2T|)]
        mag_Wr_S = abs(evalfr(Wr, s) * S_val);
        if (1 - mag_W2_T) > eps % no division by zero
            e_mags(j) = mag_Wr_S / (1 - mag_W2_T);
        else
            e_mags(j) = Inf;
        end
    end
    

    gamma_rp_vec(i) = max(c_mags);
    gamma_vec(i) = sqrt(max(d_mags_sq));
    beta_vec(i) = max(e_mags);
end


[min_gamma_rp, idx_c] = min(gamma_rp_vec);
K_opt_c = K_vec(idx_c);
fprintf('Problem 2c\n');
fprintf('Best K = %.4f, smallest gamma_rp = %.4f\n\n', K_opt_c, min_gamma_rp);

[min_gamma, idx_d] = min(gamma_vec);
K_opt_d = K_vec(idx_d);
fprintf('Problem 2d\n');
fprintf('Best K = %.4f, smallest gamma = %.4f\n\n', K_opt_d, min_gamma);

[min_beta, idx_e] = min(beta_vec);
K_opt_e = K_vec(idx_e);
fprintf('Problem 2e\n');
fprintf('Best K = %.4f, smallest beta = %.4f\n\n', K_opt_e, min_beta);