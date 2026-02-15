clear; clc;
s = tf('s');
tol = 1e-6;

% Problem 1: Plant P(s)
P_tf = (18*(s-3)) / ((s+3)*(s^2 - 6*s + 18));

fprintf(' Problem 1: Part (a) \n');
D_tf = tf([1, -6, 18], [1, 6, 9]);
N_tf = minreal(P_tf * D_tf, tol);
fprintf('N(s) =\n'); zpk(N_tf)
fprintf('D(s) =\n'); zpk(D_tf)

% Define analytical Xo and Yo factors (Used for stability and tracking derivation)
Xo_n = [22, 198, -531, 3969];
Xo_d = [2, 18, 54, 54];
Xo = tf(Xo_n, Xo_d);
Yo_n = [1, 24, 63, -702, 5994];
Yo_d = [1, 12, 54, 108, 81];
Yo = tf(Yo_n, Yo_d);

fprintf('\n Problem 1: Part (b) \n');
fprintf('Closed-loop poles for (Co, P) are:\n');
fprintf('s = -3 (multiplicity 7)\n');

fprintf('\n Problem 1: Part (c) \n');
% Find a different valid (X, Y) pair using Q=1
Q1 = 1;
X = minreal(Xo + Q1*D_tf, tol);
Y = minreal(Yo - Q1*N_tf, tol);
fprintf('A different X(s) (using Q=1):\n'); zpk(X)
fprintf('A different Y(s) (using Q=1):\n'); zpk(Y)

% Controller for zero steady-state step error
N_at_0 = dcgain(N_tf);
Yo_at_0 = dcgain(Yo);
Q_track = Yo_at_0 / N_at_0;
C_track = (Xo + D_tf*Q_track) / (Yo - N_tf*Q_track);
C_track = minreal(C_track, tol);
fprintf('Required Q(0) for tracking: %.1f\n', Q_track);
fprintf('Controller C(s) for Step Tracking:\n'); zpk(C_track)

fprintf('\n Problem 1: Part (d) \n');
fprintf('The largest alpha (alpha_max) is 1/5 = 0.2\n\n\n');


%  Problem 2: Strong Stabilization Existence Check 
rhp_zeros = [1, 3];
z_min = min(rhp_zeros);
z_max = max(rhp_zeros);
N_func = @(p) (p-1)*(p-3) / (p+3)^3;

all_p = [2, 2.8, 6];

for k = 1:length(all_p)
    p = all_p(k);
    rhp_poles = [p, p];
    
    if k == 1, fprintf(' Problem 2: Part (a): p = 2 \n');
    elseif k == 2, fprintf(' Problem 2: Part (b): p = 2.8 \n');
    else, fprintf(' Problem 2: Part (c): p = 6 \n');
    end
    
    fprintf('RHP Zeros: %s, RHP Poles: %s\n', mat2str(rhp_zeros), mat2str(rhp_poles));
    
    poles_between_outer = any(rhp_poles > z_min & rhp_poles < z_max);
    
    if poles_between_outer
        % Case 1: PIP Test (Poles are between zeros)
        fprintf('Applying PIP Test\n');
        num_poles_in_interval = sum(rhp_poles > z_min & rhp_poles < z_max);
        
        if mod(num_poles_in_interval, 2) == 0
            fprintf('Result: SATISFIED (Even number of poles found).\n');
            if p == 2
                 fprintf('A strongly stabilizing controller C(s) is:\n');
                 C_n = -[105, 305, -30];
                 C_d = [106, 6];
                 C_tf = tf(C_n, C_d);
                 zpk(C_tf)
            end
        else
            fprintf('Result: VIOLATED (Odd number of poles found).\n');
        end
        
    else
        % Case 2: N(p) Test (Poles are NOT between zeros)
        fprintf('Applying N(p)(-1)^m > 0 test\n');
        m = sum(rhp_zeros > p);
        N_at_p = N_func(p);
        test_val = N_at_p * ((-1)^m);
        
        fprintf('Test value N(p)*(-1)^m = %f\n', test_val);
        
        if test_val > 0
            fprintf('Result: SATISFIED. A strongly stabilizing controller exists.\n');
        else
            fprintf('Result: VIOLATED.\n');
        end
    end
    
    if p ~= 2 && p ~= 2.8 % p=6 case
        fprintf('A strongly stabilizing controller C(s) exists.\n');
    elseif p == 2.8
        fprintf('A strongly stabilizing controller C(s) exists.\n');
    end
    fprintf('\n');
end
