clear; clc; close all;
s = tf('s');


%% problem 1

p = 5*(s-1)/(s^2 - 4*s + 5);
disp('nominal plant P(s):');
p

w_fast = 100;
w2 = (s + 1)/(s/w_fast + 1);
w1= 0*s;
w3= 0*s;

% nevanlinna-pick

poles = [2+1i; 2-1i];
zero_loc= 1;

b_z_vals = (poles - zero_loc) ./ (poles + zero_loc);

w2_vals = zeros(2,1);
for k = 1:2
    w2_vals(k) = evalfr(w2, poles(k));
end

beta_list = w2_vals ./ b_z_vals;

pick_fun = @(g) pick_eig_calc(g, poles, beta_list);
gam_np= fzero(pick_fun, [8 12]);

fprintf('\nproblem 1\n');
fprintf('gamma (nevanlinna-pick) ~ %.6f\n', gam_np);
fprintf('alpha_max ~ %.6f\n', 1/gam_np);

[c1, cl1, gam1] = mixsyn(p, [], [], w2);

copt = minreal(c1);
disp('c_opt(s) (minreal):');
copt

cl1_r2y = feedback(p*copt, 1);
pol1= pole(cl1_r2y);

fprintf('\nclosed loop poles:\n');
disp(pol1);

l1 = p*copt;
[gm1, pm1, wg1, wp1] = margin(l1);

fprintf('gm ~ %.4f  (w = %.4f rad/s)\n', gm1, wg1);
fprintf('pm ~ %.4f deg (w = %.4f rad/s)\n', pm1, wp1);

m1  = allmargin(l1);
dm1 = m1.DelayMargin(1);

if isfield(m1,'DelayMarginFrequency')
    wdm1 = m1.DelayMarginFrequency(1);
else
    wdm1 = NaN;
end

if isnan(wdm1)
    fprintf('dm ~ %.4f s\n', dm1);
else
    fprintf('dm ~ %.4f s (w ~ %.4f rad/s)\n', dm1, wdm1);
end

figure;
step(cl1_r2y);
grid on;
title('step with c_{opt}');
xlabel('time');
ylabel('amplitude');

t1 = feedback(p*copt, 1);
w= logspace(-2, 2, 500);

figure;
bodemag(w2*t1, {w(1), w(end)});
grid on;
title('|W_2 T|');
xlabel('frequency');


%% problem 2 (nehari)

fprintf('\nproblem 2 (nehari)\n');

w2_ss= ss(w2);
m_inv_ss = ss((s^2 + 4*s + 5)/(s^2 - 4*s + 5));
b_z_ss = ss((s - 1)/(s + 1));

r_tot = w2_ss * b_z_ss * m_inv_ss;
r_tot = minreal(r_tot, 1e-4);

[r_stab, r_unstab] = stabsep(r_tot);
hsv = hankelsv(r_unstab);

if isempty(hsv)
    gam_nehari = gam_np;
else
    gam_nehari = max(hsv);
end

fprintf('gamma (nehari) ~ %.6f\n', gam_nehari);


%% problem 3 (mixed sensitivity)

fprintf('\nproblem 3\n');

w1_3 = 8*(1 + 0.1*s)/(20*s + 1);
wa_3 = 0.5*(s + 0.5)*(s + 1)/(s^2 + 4*s + 5);

fprintf('W1(s) = 8(1+0.1s)/(20s+1)\n');
fprintf('Wa(s) = 0.5(s+0.5)(s+1)/(s^2+4s+5)\n');

[k3, cl3, gam3] = mixsyn(p, w1_3, wa_3, []);
fprintf('gamma_opt ~ %.6f\n', gam3);

kopt3 = minreal(k3);
disp('k_opt(s) (minreal):');
kopt3

cl3_r2y = feedback(p*kopt3, 1);
pol3    = pole(cl3_r2y);

fprintf('\nclosed loop poles with k_{opt}(s):\n');
disp(pol3);

l3 = p*kopt3;
[gm3, pm3, wg3, wp3] = margin(l3);

fprintf('gm ~ %.4f  (w = %.4f rad/s)\n', gm3, wg3);
fprintf('pm ~ %.4f deg (w = %.4f rad/s)\n', pm3, wp3);

s3 = feedback(1, p*kopt3);
cs3 = kopt3*s3;
ms3= [w1_3*s3 ; wa_3*cs3];

n_ms = norm(ms3, inf);
fprintf('||[W1 S; Wa C S]||_inf ~ %.6f\n', n_ms);

figure;
bodemag(w1_3*s3, wa_3*cs3, {w(1), w(end)});
grid on;
title('weighted sens, control');
legend('W_1 S','W_a C S','location','best');

figure;
step(cl3_r2y);
grid on;
title('step with k_{opt}');
xlabel('time');
ylabel('amplitude');


%% helpers

function mineig = pick_eig_calc(g, z, b)
    n = length(z);
    Q = zeros(n, n);
    for i = 1:n
        for j = 1:n
            num = 1 - b(i)*conj(b(j))/(g^2);
            den = z(i) + conj(z(j));
            Q(i,j) = num/den;
        end
    end
    e = eig(Q);
    mineig = min(real(e));
end
