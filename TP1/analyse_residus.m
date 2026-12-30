clear;
clc;
close all;

D = load('releve_mvts_combines.mat');
P = load('results_sequential.mat');

t = D.t(:);
valid = P.valid(:);

q = {D.q1(:), D.q2(:)};
v = {D.qpfil1(:), D.qpfil2(:)};
acc = {D.qppfil1(:), D.qppfil2(:)};

u = {P.N1*P.Kc1*D.ifil1(:), ...
     P.N2*P.Kc2*D.ifil2(:)};

uhat = {P.uhat1, P.uhat2};
residuals = {P.r1, P.r2};

for k = 1:2

    r = residuals{k};
    rv = r(valid);
    uv = u{k}(valid);
    pv = uhat{k}(valid);

    figure;

    % Parity plot
    subplot(3,3,1);
    plot(uv,pv,'b.');
    hold on;
    lim = [min([uv;pv]),max([uv;pv])];
    plot(lim,lim,'k--');
    xlim(lim);
    ylim(lim);
    axis square;
    grid on;
    xlabel('Measured (Nm)');
    ylabel('Predicted (Nm)');
    title('Parity plot');

    % Residuals versus time
    subplot(3,3,2);
    plot(t(valid),rv,'b.');
    yline(0,'k--');
    grid on;
    xlabel('Time (s)');
    ylabel('Residual (Nm)');
    title('Residual versus time');

    % Histogram
    subplot(3,3,3);
    histogram(rv,'Normalization','pdf');
    grid on;
    xlabel('Residual (Nm)');
    title('Histogram');

    % QQ-plot without toolbox
    subplot(3,3,4);
    nr = numel(rv);
    prob = ((1:nr)'-0.5)/nr;
    z = sqrt(2)*erfinv(2*prob-1);

    plot(z,sort(rv),'b.');
    hold on;
    plot(z,mean(rv)+std(rv)*z,'k--');
    grid on;
    xlabel('Normal quantiles');
    ylabel('Residual quantiles (Nm)');
    title('QQ-plot');

    % Residuals versus position
    subplot(3,3,5);
    plot(q{k}(valid),rv,'b.');
    yline(0,'k--');
    grid on;
    xlabel('Position (rad)');
    ylabel('Residual (Nm)');

    % Residuals versus velocity
    subplot(3,3,6);
    plot(v{k}(valid),rv,'b.');
    yline(0,'k--');
    grid on;
    xlabel('Velocity (rad/s)');
    ylabel('Residual (Nm)');

    % Residuals versus acceleration
    subplot(3,3,7);
    plot(acc{k}(valid),rv,'b.');
    yline(0,'k--');
    grid on;
    xlabel('Acceleration (rad/s^2)');
    ylabel('Residual (Nm)');

    % Autocorrelation
    subplot(3,3,8);

    idx = find(valid);
    assert(all(diff(idx)==1), ...
           'Validation must be contiguous');

    e = rv-mean(rv);
    L = min(100,floor(nr/5));
    acf = zeros(L+1,1);

    for lag = 0:L
        acf(lag+1) = ...
            sum(e(1:nr-lag).*e(1+lag:nr)) ...
            /sum(e.^2);
    end

    stem(0:L,acf,'filled');
    hold on;
    band = 1.96/sqrt(nr);
    yline(band,'r--');
    yline(-band,'r--');
    grid on;
    xlabel('Lag (samples)');
    title('Autocorrelation');

    % Residuals near velocity reversals
    subplot(3,3,9);

    nearZero = valid & abs(v{k})<0.5;

    plot(t(valid),rv,'b.');
    hold on;
    plot(t(nearZero),r(nearZero),'r.');
    grid on;
    xlabel('Time (s)');
    ylabel('Residual (Nm)');
    title('Near-zero velocity');
    legend('All','|v| < 0.5');

    sgtitle(['Axis ',num2str(k), ...
             ' - Sequential model diagnostics']);

    fprintf('\nAxis %d\n',k);
    fprintf('Lag-1 autocorrelation: %.4f\n',acf(2));

    positive = valid & v{k}>0.5;
    negative = valid & v{k}<-0.5;

    fprintf('Positive velocity RMSE: %.6f\n', ...
        sqrt(mean(r(positive).^2)));

    fprintf('Negative velocity RMSE: %.6f\n', ...
        sqrt(mean(r(negative).^2)));

    fprintf('Near-zero velocity RMSE: %.6f\n', ...
        sqrt(mean(r(nearZero).^2)));

end

