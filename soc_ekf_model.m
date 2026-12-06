%% Robustness of EKF-based Battery SoC Estimation

clear; clc; close all; rng(1);

%% 1. Nominal battery (1-RC Thevenin) and "drive-cycle-like" current
P.Qn = 2.5*3600;   % capacity [C] (2.5 Ah)
P.R0 = 0.05;       % ohmic resistance [ohm]
P.R1 = 0.02;       % polarisation resistance [ohm]
P.C1 = 2000;       % polarisation capacitance [F]
P.dt = 1;          % sample time [s]
P.eta = 1;         % coulombic efficiency
N  = 7000;
I  = make_current(N, P);   % + = discharge
z0_true = 0.9;
sV = 0.005;        % voltage noise std [V]
sI = 0.02;         % current noise std [A]
nMC = 10;          % Monte Carlo runs per setting

%% 2. Baseline figure: wrong initial SoC (0.5 vs true 0.9)
[z, Vt] = sim_truth(I, P, z0_true);
Vm = Vt + sV*randn(N,1);  Im = I + sI*randn(N,1);
zcc = estimate('cc',   Vm, Im, P, 0.5);
zek = estimate('ekf',  Vm, Im, P, 0.5);
zae = estimate('aekf', Vm, Im, P, 0.5);
t = (0:N-1)'*P.dt/3600;
figure('Name','Baseline');
subplot(2,1,1); plot(t,z,'k',t,zcc,'r--',t,zek,'b',t,zae,'g'); grid on;
legend('True','Coulomb counting','EKF','Adaptive EKF','Location','best');
ylabel('SoC'); title('SoC estimation, initial guess 0.5 (true 0.9)');
subplot(2,1,2); plot(t,100*(zcc-z),'r--',t,100*(zek-z),'b',t,100*(zae-z),'g'); grid on;
ylabel('Error [% SoC]'); xlabel('Time [h]');

%% 3. Experiment A: initial-SoC error (EKF)
z0_guess = [0.9 0.7 0.5 0.3];
A = zeros(numel(z0_guess), 3);
for i = 1:numel(z0_guess)
    r = zeros(nMC,2);
    for m = 1:nMC
        Vm = Vt + sV*randn(N,1);  Im = I + sI*randn(N,1);
        e = estimate('ekf', Vm, Im, P, z0_guess(i)) - z;
        r(m,:) = [100*sqrt(mean(e.^2)), conv_time(e, 0.02, P.dt)];
    end
    A(i,:) = [z0_guess(i), mean(r(:,1)), mean(r(:,2), 'omitnan')];
end
TA = array2table(A, 'VariableNames', {'InitGuess','RMSE_pct','ConvTime_s'});
disp('--- Exp A: effect of initial SoC error (EKF) ---'); disp(TA);

%% 4. Experiment B: R0 mismatch (true R0 scaled, filter keeps nominal R0)
scale = [1 1.2 1.5 2.0];
B = zeros(numel(scale), 3);
for i = 1:numel(scale)
    Pt = P;  Pt.R0 = P.R0*scale(i);
    [zt, Vtt] = sim_truth(I, Pt, z0_true);
    r = zeros(nMC,2);
    for m = 1:nMC
        Vm = Vtt + sV*randn(N,1);  Im = I + sI*randn(N,1);
        r(m,1) = 100*rms_(estimate('ekf',  Vm, Im, P, z0_true) - zt);
        r(m,2) = 100*rms_(estimate('aekf', Vm, Im, P, z0_true) - zt);
    end
    B(i,:) = [scale(i), mean(r(:,1)), mean(r(:,2))];
end
TB = array2table(B, 'VariableNames', {'R0_scale','EKF_RMSE_pct','aEKF_RMSE_pct'});
disp('--- Exp B: R0 parameter mismatch ---'); disp(TB);

%% 5. Experiment C: current-sensor bias
bias = [0 0.02 0.05 0.1];
C = zeros(numel(bias), 4);
for i = 1:numel(bias)
    r = zeros(nMC,3);
    for m = 1:nMC
        Vm = Vt + sV*randn(N,1);  Im = I + sI*randn(N,1) + bias(i);
        r(m,1) = 100*rms_(estimate('cc',   Vm, Im, P, z0_true) - z);
        r(m,2) = 100*rms_(estimate('ekf',  Vm, Im, P, z0_true) - z);
        r(m,3) = 100*rms_(estimate('aekf', Vm, Im, P, z0_true) - z);
    end
    C(i,:) = [bias(i), mean(r)];
end
TC = array2table(C, 'VariableNames', {'Bias_A','CC_RMSE_pct','EKF_RMSE_pct','aEKF_RMSE_pct'});
disp('--- Exp C: current sensor bias ---'); disp(TC);

%% 6. Summary plots
figure('Name','Robustness');
subplot(1,3,1); plot(A(:,1), A(:,3), 'o-'); grid on;
xlabel('Initial SoC guess'); ylabel('Convergence time [s]'); title('A: init error');
subplot(1,3,2); plot(B(:,1), B(:,2), 'bo-', B(:,1), B(:,3), 'gs-'); grid on;
xlabel('R0 true / R0 nominal'); ylabel('RMSE [% SoC]'); legend('EKF','aEKF'); title('B: R0 mismatch');
subplot(1,3,3); plot(C(:,1), C(:,2), 'r^-', C(:,1), C(:,3), 'bo-', C(:,1), C(:,4), 'gs-'); grid on;
xlabel('Current bias [A]'); ylabel('RMSE [% SoC]'); legend('CC','EKF','aEKF'); title('C: sensor bias');

%% ================= Local functions =================
function v = ocv(z),  v = 3.0 + 1.2*z - 1.0*z.^2 + 0.9*z.^3; end
function d = docv(z), d = 1.2 - 2.0*z + 2.7*z.^2; end
function r = rms_(e), r = sqrt(mean(e.^2)); end

function I = make_current(N, P)
% Piecewise-constant pulsed profile with rests and regen; scaled to use ~70% capacity
I = zeros(N,1); k = 1;
while k <= N
    len = randi([10 60]);  q = rand;
    if q < 0.15,     lvl = 0;
    elseif q < 0.25, lvl = -1;
    else,            lvl = 0.5 + 2.5*rand;
    end
    I(k:min(k+len-1,N)) = lvl;  k = k + len;
end
I = I * (0.7*P.Qn/(sum(I)*P.dt));
end

function [z, Vt] = sim_truth(I, P, z0)
N = numel(I); z = zeros(N,1); Vt = zeros(N,1);
a = exp(-P.dt/(P.R1*P.C1)); V1 = 0; zk = z0;
for k = 1:N
    z(k) = zk;  Vt(k) = ocv(zk) - V1 - P.R0*I(k);
    zk = zk - P.eta*I(k)*P.dt/P.Qn;
    V1 = a*V1 + P.R1*(1-a)*I(k);
end
end

function [zh, R0h] = estimate(method, Vm, Im, Pe, z0)
N = numel(Vm); zh = zeros(N,1); R0h = Pe.R0*ones(N,1);
if strcmp(method,'cc')
    zk = z0;
    for k = 1:N, zh(k) = zk; zk = zk - Pe.eta*Im(k)*Pe.dt/Pe.Qn; end
    return
end
a = exp(-Pe.dt/(Pe.R1*Pe.C1));
adapt = strcmp(method,'aekf');
if adapt
    x = [z0; 0; Pe.R0]; Pc = diag([0.1 1e-2 1e-3]); Qc = diag([1e-8 1e-6 1e-9]); F = diag([1 a 1]);
else
    x = [z0; 0];        Pc = diag([0.1 1e-2]);      Qc = diag([1e-8 1e-6]);      F = diag([1 a]);
end
n = numel(x); Rv = 1e-4;
for k = 1:N
    % measurement update
    if adapt, R0k = x(3); H = [docv(x(1)) -1 -Im(k)]; else, R0k = Pe.R0; H = [docv(x(1)) -1]; end
    Vp = ocv(x(1)) - x(2) - R0k*Im(k);
    S = H*Pc*H' + Rv;  K = Pc*H'/S;
    x = x + K*(Vm(k) - Vp);  Pc = (eye(n) - K*H)*Pc;
    x(1) = min(max(x(1),0),1);
    zh(k) = x(1);  if adapt, R0h(k) = x(3); end
    % time update
    x(1) = x(1) - Pe.eta*Im(k)*Pe.dt/Pe.Qn;
    x(2) = a*x(2) + Pe.R1*(1-a)*Im(k);
    Pc = F*Pc*F' + Qc;
end
end

function tc = conv_time(e, thr, dt)
idx = find(abs(e) >= thr, 1, 'last');
if isempty(idx), tc = 0; elseif idx == numel(e), tc = NaN; else, tc = idx*dt; end
end
