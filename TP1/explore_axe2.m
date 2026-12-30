clear;
clc;
close all;

D = load('releve_vit_cste_axe2.mat');

t = D.t;

figure;

% Positions
subplot(3,1,1);
plot(t, D.q2, 'b');
hold on;
plot(t, D.qd2, 'r--');
grid on;
xlabel('Time (s)');
ylabel('Position (rad)');
legend('Measured', 'Desired');
title('Axis 2 - Position');

% Velocities
subplot(3,1,2);
plot(t, D.qp2, 'b');
hold on;
plot(t, D.qpfil2, 'r');
grid on;
xlabel('Time (s)');
ylabel('Velocity (rad/s)');
legend('Raw', 'Filtered');
title('Axis 2 - Velocity');

% Motor currents
subplot(3,1,3);
plot(t, D.i2, 'b');
hold on;
plot(t, D.ifil2, 'r');
grid on;
xlabel('Time (s)');
ylabel('Current (A)');
legend('Raw', 'Filtered');
title('Axis 2 - Motor current');

%% M1.3
% Velocity as a function of sample index
figure;
plot(D.qp2, 'b');
hold on;
plot(D.qpfil2, 'r');
grid on;
xlabel('Sample index');
ylabel('Velocity (rad/s)');
legend('Raw', 'Filtered');
title('Constant-velocity sequences');

% Current as a function of position
figure;
plot(D.q2, D.i2, 'b');
hold on;
plot(D.q2, D.ifil2, 'r');
grid on;
xlabel('Position (rad)');
ylabel('Current (A)');
legend('Raw', 'Filtered');
title('Current versus position');

% 3D relationship
figure;
plot3(D.q2, D.qp2, D.ifil2, '.');
grid on;
xlabel('Position (rad)');
ylabel('Velocity (rad/s)');
zlabel('Filtered current (A)');
title('Current, position and velocity');
view(3);

%% M1.4
dt = diff(D.t);
Ts = median(dt);

boundaries = find(dt <= 0 | dt > 1.5*Ts);

starts = [1; boundaries+1];
ends = [boundaries; numel(D.t)];

fprintf('\nDetected sequences:\n');

for k = 1:numel(starts)

    idx = starts(k):ends(k);

    fprintf(['Sequence %d: samples %d to %d, ' ...
        'mean velocity = %.4f rad/s\n'], ...
        k, starts(k), ends(k), ...
        mean(D.qpfil2(idx)));
end

figure;
plot(D.qpfil2);
hold on;

for k = 1:numel(boundaries)
    xline(boundaries(k)+0.5, 'r--');
end

grid on;
xlabel('Sample index');
ylabel('Velocity (rad/s)');
title('Detected sequence boundaries');

%% M1.5

n = numel(D.t);

% Check finite values
finiteMask = isfinite(D.t) & ...
    isfinite(D.q2) & ...
    isfinite(D.qp2) & ...
    isfinite(D.qpfil2) & ...
    isfinite(D.i2) & ...
    isfinite(D.ifil2);

% Exclude velocities close to zero
velocityMask = abs(D.qpfil2) > 1 & ...
    abs(D.qp2) > 1;

% Check constant-velocity plateaus
plateauMask = false(n,1);

% Exclude sequence edges
edgeMask = false(n,1);

for k = 1:numel(starts)

    idx = starts(k):ends(k);

    vref = median(D.qpfil2(idx));

    plateauMask(idx) = ...
        abs(D.qpfil2(idx)-vref) <= 0.05*abs(vref);

    if numel(idx) > 20
        edgeMask(idx(11:end-10)) = true;
    end
end

% Final quality mask
qualityMask = finiteMask & velocityMask & ...
    plateauMask & edgeMask;

% Display results
fprintf('\n--- Data quality ---\n');
fprintf('Total samples: %d\n', n);
fprintf('Accepted samples: %d\n', sum(qualityMask));
fprintf('Rejected samples: %d\n', sum(~qualityMask));
fprintf('Retention rate: %.2f %%\n', ...
    100*sum(qualityMask)/n);

% Visualize rejected measurements
figure;
plot(D.qpfil2, 'b');
hold on;

rejected = find(~qualityMask);

plot(rejected, D.qpfil2(rejected), 'r.');

grid on;
xlabel('Sample index');
ylabel('Velocity (rad/s)');
legend('Filtered velocity', 'Rejected samples');
title('Data quality mask - Axis 2');

% Save results for M2
save('audit_axe2.mat', 'qualityMask', ...
    'starts', 'ends', 'boundaries');
