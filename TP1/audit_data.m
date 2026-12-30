clear;
clc;
close all;

D1 = load('releve_vit_cste_axe1.mat');
D2 = load('releve_vit_cste_axe2.mat');
D3 = load('releve_mvts_combines.mat');

datasets = {D1, D2, D3};
names = {'Axis 1', 'Axis 2', 'Combined motions'};

for k = 1:3

    D = datasets{k};
    t = D.t(:);
    n = numel(t);
    dt = diff(t); % M1.2

    figure;
    plot(dt, '.-');
    hold on;
    yline(median(dt), 'r--');
    ylim([0, 1.2*median(dt)]);
    grid on;
    xlabel('Sample index');
    ylabel('Sampling interval (s)');
    title(['Time step - ', names{k}]);

    fprintf('\n--- %s ---\n', names{k});
    fprintf('Number of samples: %d\n', n);
    fprintf('Recorded duration: %.4f s\n', t(end)-t(1));
    fprintf('Median sampling period: %.6f s\n', median(dt));
    fprintf('Sampling frequency: %.2f Hz\n', 1/median(dt));
    fprintf('Repeated or reversed timestamps: %d\n', sum(dt<=0));

    fields = fieldnames(D);

    for j = 1:numel(fields)
        x = D.(fields{j});

        if numel(x) > 1
            if numel(x) ~= n
                fprintf('Length mismatch: %s\n', fields{j});
            end

            fprintf('%s: %d invalid values\n', ...
                fields{j}, sum(~isfinite(x(:))));
        end
    end
end