%% pgcb_loadflow.m
% 4-bus Gauss-Seidel load flow with pi-line modeling and line flow/loss calculation
% Base: 100 MVA, 230 kV (line-to-line)

clc; clear; close all;

%% ---------------------------
% Given system data
%% ---------------------------
Sbase = 100e6;        % VA
Vbase_LL = 230e3;     % V line-to-line
Zbase = (Vbase_LL^2) / Sbase;   % ohm (three-phase base)
Ybase = 1 / Zbase;

% Line parameters (per km)
Rprim = 0.057;        % ohm/km
Xprim = 0.35;         % ohm/km
Bprim_uS = 3.1;       % microS/km per phase (shunt susceptance)

% Line lengths (km)
L12 = 50;
L23 = 100;
L14 = 120;
L34 = 80;

% Build list of branches: [from to length_km]
branches = [1 2 L12;
            2 3 L23;
            1 4 L14;
            3 4 L34];

nbus = 4;
nbr = size(branches,1);

%% compute per-unit series impedances and shunt admittances (per phase)
Y_series_pu = zeros(nbr,1);
Y_shunt_half_pu = zeros(nbr,1); % half at each end

for k = 1:nbr
    len = branches(k,3);
    R = Rprim * len;
    X = Xprim * len;
    z_line = R + 1j*X;          % ohm (series)
    y_series = 1 / z_line;      % S (siemens)
    % shunt susceptance total per phase:
    B_total = Bprim_uS * 1e-6 * len;  % S (imag positive)
    y_shunt = 1j * B_total;           % S

    % convert to per-unit (use Zbase, Ybase)
    z_pu = z_line / Zbase;
    y_series_pu(k) = 1 / z_pu;                % pu
    y_shunt_pu_total = y_shunt / (1/Zbase);   % since Ybase = 1/Zbase
    y_shunt_half_pu(k) = y_shunt_pu_total / 2;
end

%% Assemble Ybus (n x n)
Ybus = zeros(nbus, nbus);
for k = 1:nbr
    i = branches(k,1);
    j = branches(k,2);
    y = y_series_pu(k);
    b2 = y_shunt_half_pu(k);
    % off-diagonals
    Ybus(i,j) = Ybus(i,j) - y;
    Ybus(j,i) = Ybus(j,i) - y;
    % diag
    Ybus(i,i) = Ybus(i,i) + y + b2;
    Ybus(j,j) = Ybus(j,j) + y + b2;
end

%% ---------------------------
% Bus data (per-unit on 100 MVA)
% busType: 1=Slack, 2=PV, 3=PQ
%% ---------------------------
busType = [1 2 3 3];   % Bus 1 slack, Bus 2 PV, Bus 3 PQ, Bus4 PQ

V = [1.02; 1.01; 1.0; 1.0];   % initial voltages (pu). Slack & PV magnitudes preset
ang = [0; 0; 0; 0];           % initial angles (rad)
V = V .* exp(1j*ang);

% Specified P (generation positive) and Q (generation positive).
% Using given generation and loads:
% Bus1 slack: unknown P, Q (will supply balance)
P = zeros(nbus,1); Q = zeros(nbus,1);
P(2) = 60 / 100;   % Bus2 gen: 60 MW -> 0.6 pu
P(3) = -96 / 100;  % Bus3 load: -0.96 pu
Q(3) = -56 / 100;  % Bus3 Q load: -0.56 pu
P(4) = -76 / 100;  % Bus4 load: -0.76 pu
Q(4) = -26 / 100;  % Bus4 Q load: -0.26 pu

% Note: Slack bus P(1),Q(1) unknown -> will be found from mismatch

%% Gauss-Seidel iteration settings
maxIter = 1000;
tol = 1e-8;

V_history = zeros(nbus, maxIter);
converged = false;

for k = 1:maxIter
    Vprev = V;
    % Update each non-slack bus
    for i = 1:nbus
        if busType(i) == 1
            % Slack - keep fixed
            V(i) = 1.02 * exp(1j*0);
            continue;
        end

        % compute sum_j != i Yij * Vj
        sumYV = 0;
        for j = 1:nbus
            if j ~= i
                sumYV = sumYV + Ybus(i,j) * V(j);
            end
        end

        if busType(i) == 3  % PQ bus
            S_spec = P(i) + 1j*Q(i);      % pu (note loads are negative)
            V(i) = (1 / Ybus(i,i)) * ( conj(S_spec) / conj(V(i)) - sumYV );
        elseif busType(i) == 2  % PV bus
            % For PV bus we have specified P and |V|. We iterate by updating V
            % using current Q estimate, then enforce magnitude.
            % Estimate Q using current voltages:
            Iinj = Ybus(i,:) * V;                % injection current
            Sinj = V(i) * conj(Iinj);            % S = V * I*
            Qcalc = imag(Sinj);                  % current actual Q (pu)
            % Form temporary S using specified P and computed Qcalc
            S_temp = P(i) + 1j*Qcalc;
            % update complex V using PQ formula with S_temp
            Vtmp = (1 / Ybus(i,i)) * ( conj(S_temp) / conj(V(i)) - sumYV );
            % enforce voltage magnitude (set to specified 1.01 pu)
            V(i) = 1.01 * exp(1j * angle(Vtmp));
        end
    end

    V_history(:,k) = V;

    if max(abs(V - Vprev)) < tol
        fprintf('Gauss-Seidel converged in %d iterations.\n', k);
        V_history(:,k+1:end) = [];
        converged = true;
        break;
    end
end

if ~converged
    warning('Gauss-Seidel did not converge in %d iterations.', maxIter);
end

%% Final bus voltages and angles
Vmag = abs(V);
Vang_deg = rad2deg(angle(V));

% Compute bus injections S = V * conj(I) where I = Ybus * V
Ibus = Ybus * V;
Sbus_pu = V .* conj(Ibus);   % P + jQ in pu (positive = injection into network)
Pbus_pu = real(Sbus_pu);
Qbus_pu = imag(Sbus_pu);

% Convert to MW / MVar
Pbus_MW = Pbus_pu * (Sbase/1e6);
Qbus_MVar = Qbus_pu * (Sbase/1e6);

%% Line flows and losses (sending and receiving)
LineResults = struct();
total_loss_MW = 0;
total_loss_MVar = 0;

for k = 1:nbr
    i = branches(k,1);
    j = branches(k,2);
    y = y_series_pu(k);
    b2 = y_shunt_half_pu(k);

    % Current from i to j (including half shunt at sending end)
    I_ij = y * (V(i) - V(j)) + b2 * V(i);
    S_ij_va = V(i) * conj(I_ij) * Sbase;   % VA
    P_ij_MW = real(S_ij_va) / 1e6;
    Q_ij_MVar = imag(S_ij_va) / 1e6;

    % Current from j to i
    I_ji = y * (V(j) - V(i)) + b2 * V(j);
    S_ji_va = V(j) * conj(I_ji) * Sbase;
    P_ji_MW = real(S_ji_va) / 1e6;
    Q_ji_MVar = imag(S_ji_va) / 1e6;

    loss_MW = P_ij_MW + P_ji_MW;    % should be positive
    loss_MVar = Q_ij_MVar + Q_ji_MVar;

    LineResults(k).from = i;
    LineResults(k).to = j;
    LineResults(k).P_from_MW = P_ij_MW;
    LineResults(k).Q_from_MVar = Q_ij_MVar;
    LineResults(k).P_to_MW = P_ji_MW;
    LineResults(k).Q_to_MVar = Q_ji_MVar;
    LineResults(k).loss_MW = loss_MW;
    LineResults(k).loss_MVar = loss_MVar;

    total_loss_MW = total_loss_MW + loss_MW;
    total_loss_MVar = total_loss_MVar + loss_MVar;
end

%% Slack bus generation (MW, MVar) - the slack injection is Pbus(1), Qbus(1)
P_slack_MW = Pbus_MW(1);
Q_slack_MVar = Qbus_MVar(1);

%% Check voltage limits (±5%)
Vmin = 0.95; Vmax = 1.05;
within_limits = all((Vmag >= Vmin) & (Vmag <= Vmax));

%% ---------------------------
% Display results
%% ---------------------------
fprintf('\nFinal Bus Voltages:\n');
Tbus = table((1:nbus)', Vmag, Vang_deg, Pbus_MW, Qbus_MVar, ...
    'VariableNames', {'Bus','V_pu','Angle_deg','P_injection_MW','Q_injection_MVar'});
disp(Tbus);

fprintf('Voltage limits ±5%%: All buses within limits? %s\n', string(within_limits));

fprintf('\nLine Flows and Losses (sending-end -> receiving-end):\n');
Tlines = cell(nbr,1);
for k = 1:nbr
    i = LineResults(k).from;
    j = LineResults(k).to;
    fprintf('Line %d-%d : P_from = %.4f MW, Q_from = %.4f MVar | P_to = %.4f MW, Q_to = %.4f MVar | Loss = %.4f MW\n', ...
        i, j, LineResults(k).P_from_MW, LineResults(k).Q_from_MVar, ...
        LineResults(k).P_to_MW, LineResults(k).Q_to_MVar, LineResults(k).loss_MW);
end

fprintf('\nTotal system losses: P_loss = %.4f MW, Q_loss = %.4f MVar\n', total_loss_MW, total_loss_MVar);

fprintf('\nSlack bus generation (Bus-1): P = %.4f MW, Q = %.4f MVar\n', P_slack_MW, Q_slack_MVar);

%% Print a neat bus table similar to the one you requested:
fprintf('\nNeat Bus Table (Voltage & Angle):\n');
fprintf('| Bus | Voltage (pu) | Angle (deg) |\n');
for i = 1:nbus
    fprintf('| %d  |   %8.4f    |   %7.3f   |\n', i, Vmag(i), Vang_deg(i));
end

%% Optional: Plot convergence of magnitudes
if size(V_history,2) > 1
    iters = 1:size(V_history,2);
    figure; 
    plot(iters, V_history(3,:), '-o'); hold on;
    plot(iters, V_history(4,:), '-s');
    xlabel('Iteration'); ylabel('Voltage magnitude (pu)');
    legend('|V_3|','|V_4|'); grid on; title('Convergence of Bus Voltages');
end

%% End of script
