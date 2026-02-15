# Control System Design Course (EEE444/544)

This repository contains homework reports and MATLAB implementations for the Control System Design course at Bilkent University. The assignments cover advanced topics in classical and robust control, focusing on $H_{\infty}$ optimization, loop shaping, and stability analysis for uncertain systems.

***course link:*** https://catalog.bilkent.edu.tr/course/c14444.html

<br>

## Homework 5 - Mixed-Sensitivity Minimization via Nehari’s Theorem
Implemented a full $H_{\infty}$ synthesis procedure to solve the mixed-sensitivity problem without using black-box commands. The process involved inner-outer factorization, spectral factorization, and a bisection search algorithm using Nehari's Theorem to find the optimal performance level $\gamma_{opt}$ and the corresponding controller $C(s)$.

<br>

## Homework 4 - Robust Stability and $H_{\infty}$ Performance
Explored robust stabilization for plants with unstable poles and RHP zeros. Solved the weighted complementary sensitivity minimization problem $||\alpha(s+1)T(s)||_{\infty} < 1$ using both the Nevanlinna-Pick interpolation method and the Nehari approach. Verified results using MATLAB's `mixsyn` and performed time-domain verification of the non-minimum phase behavior.

<br>

## Homework 3 - Coprime Factorization and Strong Stabilization
Focused on the fractional representation of systems. Tasks included finding coprime factorizations ($N/D$) in $\mathcal{H}_{\infty}$, implementing Youla Parametrization to satisfy steady-state tracking requirements, and testing the Parity Interlacing Property (PIP) to determine the existence of strongly stabilizing (stable) controllers for various plant configurations.

<br>

## Homework 2 - PI Controller Optimization and Robust Performance
Analyzed a nominal plant with time delay $P(s)=e^{-0.06s}\frac{2(s+1)}{s^{2}-2s+2}$. Conducted a sweep of the stable gain range $K \in (1.54, 11.18)$ to maximize gain, phase, and delay margins. Evaluated various $H_{\infty}$ performance objectives, including nominal performance, robust performance, and mixed-sensitivity minimization.

<br>

## Homework 1 - Uncertainty Modeling and Kharitonov Stability
Developed a tight second-order stable weight $W(s)$ to bound additive plant uncertainty across a parameter space. Applied the Routh-Hurwitz criterion to optimize PID gains for maximum delay margin and utilized Kharitonov’s Theorem and the 16-plant theorem to analyze the stability of interval polynomial families.
