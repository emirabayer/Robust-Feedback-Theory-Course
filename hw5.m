clear; clc; close all;

%% part a

s = tf('s');

% plant definitions
N =(5*(s-1))/(s^2+4*s+5);
D =(s^2-4*s+5)/(s^2+4*s+5);
P = minreal(N/D);

% inner outer factorization
Ni= (s-1)/(s+1);
No= (5*(s+1))/(s^2+4*s+5);

Di=D;
Do=tf(1);

% weights
W1 =8*(1+0.1*s)/(20*s+1);
W2 =0.1*(s+0.5);

% equivalence check
Wa_hw4 = 0.5*(s+0.5)*(s+1)/(s^2+4*s+5);
W_equiv = minreal(W2*(No/Do));

err_a=norm(Wa_hw4 - W_equiv, inf);
fprintf('part a: norm diff = %.4e\n', err_a);


%% part b

% solving X(s) from bezout
unstable_poles = roots([1 -4 5]);
p = unstable_poles(1);

val_N =evalfr(N,p);
target_X = 1/val_N;

% X = (x1*s + x0)/(s+1)
rhs = target_X*(p+1);
x1 =imag(rhs)/imag(p);
x0 = real(rhs) - x1*real(p);

fprintf('\npart b results:\n');
fprintf('x1=%.4f, x0=%.4f\n',x1,x0);

if abs(x1) < 1e-10
    X = tf(x0, [1, 1]);
else
    X = tf([x1, x0], [1, 1]);
end

disp('X(s):'); zpk(X)

Y=minreal((1-N*X)/D, 1e-6);
disp('Y(s):'); zpk(Y)


%% part c

% spectral factorization

[n1,d1] = tfdata(W1,'v');
[n2,d2] = tfdata(W2,'v');

% minus s polys
n1_m =n1.*((-1).^(length(n1)-1:-1:0));
d1_m = d1.*((-1).^(length(d1)-1:-1:0));
n2_m= n2.*((-1).^(length(n2)-1:-1:0));

% squared magnitudes
num_sq = conv(n1_m,n1);
den_sq = conv(d1_m,d1);
num2_sq = conv(n2_m,n2);

% common denom is den_sq since d2 is 1
% padding needed for addition
term2 = conv(num2_sq,den_sq);
len1=length(num_sq);
len2=length(term2);

if len1<len2
    num_sq = [zeros(1,len2-len1) num_sq];
elseif len2<len1
    term2 = [zeros(1,len1-len2) term2];
end

total_num = num_sq +term2;

r_num =roots(total_num);
r_den = roots(den_sq);

% select stable roots
z_g = r_num(real(r_num)<0);
p_g= r_den(real(r_den)<0);

% gain calculation
k_sq = total_num(1)/den_sq(1);
K_g= sqrt(abs(k_sq));

G = zpk(z_g,p_g,K_g);
G =minreal(G);

fprintf('\npart c: G found\n');
zpk(G)


%% part d

% bisection setup
V = minreal(W1*W2/G);

% precompute minus s terms
get_neg = @(H) neg_s_helper(H);
Ni_bar = get_neg(Ni);
Di_bar = get_neg(Di);
W1_bar = get_neg(W1);
G_bar = get_neg(G);
No_bar = get_neg(No);
V_bar = get_neg(V);

T1 = minreal(Ni_bar*Di_bar*W1_bar*inv(G_bar)*W1);
T2 = minreal(Di_bar*G*No*X);

g_min = norm(V,inf)*1.001;
g_max = 1000;
tol =1e-5;
cnt =0;

fprintf('\nstarting bisection...\n');

while (g_max - g_min) > tol && cnt < 50
    cnt = cnt+1;
    g_val = (g_max + g_min)/2;

    % step 1: V_gamma
    % g^2 - V_bar*V
    rhs_poly = g_val^2 - V_bar*V;
    [nr,dr] =tfdata(rhs_poly,'v');
    
    z_vg = roots(nr); 
    z_vg=z_vg(real(z_vg)<0);
    p_vg=roots(dr);
    p_vg = p_vg(real(p_vg)<0);
    
    kvg = sqrt(abs(nr(1)/dr(1)));
    V_gam = zpk(z_vg,p_vg,kvg);

    % step 2: nehari
    % tight tolerance needed for cancellations
    R_gam = minreal(inv(V_gam)*(T1-T2), 1e-6);
    [~,Ru] = stabsep(R_gam);

    if isempty(Ru)
        g1 = 0;
    else
        [Au,Bu,Cu,~] = ssdata(Ru);
        Wc = lyap(-Au, Bu*Bu');
        Wo = lyap(-Au', Cu'*Cu);
        g1=sqrt(max(eig(Wc*Wo)));
    end

    if g1 <=1
        g_max = g_val;
    else
        g_min = g_val;
    end
end

g_opt = g_max;
fprintf('optimal gamma: %.5f\n',g_opt);

% reconstruction of controller
g_val = g_opt;
rhs_poly =g_val^2 - V_bar*V;
[nr,dr]= tfdata(rhs_poly,'v');
z_vg= roots(nr); z_vg = z_vg(real(z_vg)<0);
p_vg= roots(dr); p_vg = p_vg(real(p_vg)<0);
V_gam = zpk(z_vg,p_vg,sqrt(abs(nr(1)/dr(1))));

R_gam= minreal(inv(V_gam)*(T1-T2), 1e-6);
[~,Ru] =stabsep(R_gam);

[A,B,C_mat,~]= ssdata(Ru);
Wc = lyap(-A, B*B');
Wo = lyap(-A', C_mat'*C_mat);
[Ev,EVal]= eig(Wc*Wo);
[g1_sq,idx] = max(diag(EVal));
g1 = sqrt(g1_sq);

x_mx = Ev(:,idx);
y_mx = (1/g1)*Wo*x_mx;

NumF= ss(A,x_mx,C_mat,0);
DenF= ss(-A',y_mx,B',0);
F_opt= minreal(g1*NumF/DenF, 1e-6);

Q1_opt = minreal(R_gam - F_opt, 1e-6);
Q_opt = minreal(V_gam*Q1_opt, 1e-6);
Q_c= minreal(Q_opt/(No*Do*G), 1e-6);

NumC= minreal(X + D*Q_c, 1e-6);
DenC= minreal(Y - N*Q_c, 1e-6);
C_opt = minreal(NumC/DenC, 1e-6);

fprintf('\nC_opt found:\n');
zpk(C_opt)


% verification
L = minreal(P*C_opt, 1e-6);
S = minreal(inv(1+L), 1e-6);
T = minreal(L*S, 1e-6);

g_achieved=norm([W1*S; W2*T], inf, 1e-6);
fprintf('achieved gamma: %.5f\n', g_achieved);

% plots for report
w=logspace(-2,2,500);
S_mag = squeeze(abs(freqresp(S,w)));
T_mag = squeeze(abs(freqresp(T,w)));
inv_W1 = squeeze(abs(freqresp(g_opt/W1,w)));
inv_W2 = squeeze(abs(freqresp(g_opt/W2,w)));

figure;
subplot(2,1,1);
loglog(w,S_mag,'b',w,inv_W1,'r--'); grid on;
legend('|S|','bound \gamma/|W_1|'); title('sensitivity check');

subplot(2,1,2);
loglog(w,T_mag,'b',w,inv_W2,'r--'); grid on;
legend('|T|','bound \gamma/|W_2|'); title('complementary check');

figure;
nyquist(L); title('nyquist L'); axis([-2 2 -2 2]); grid on;


%% helpers

function Hm = neg_s_helper(H)
    [n,d] = tfdata(H,'v');
    nm = n.*((-1).^((length(n)-1):-1:0));
    dm = d.*((-1).^((length(d)-1):-1:0));
    Hm = tf(nm,dm);
end