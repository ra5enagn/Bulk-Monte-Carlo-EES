function plotSimulationResults(avg_results, params, sim_results)
% PLOTSIMULATIONRESULTS - Visualize velocity-field curves and time evolution
%
% Inputs:
%   avg_results - Structure from averageResults
%   params - Structure from initializePhysicalConstants
%   sim_results - Structure from runMonteCarloSimulation
%
% Outputs: None (generates figures)
%
% Dependencies: None

%% Figure 3: Velocity-field characteristics
figure(3)

subplot(2, 2, 1)
grid on
plot(params.fieldy, avg_results.e_avg_time / params.q)
title('Average Energy vs Electric Field')
xlabel('Electric Field (V/m)')
ylabel('Energy (eV)')
grid off

subplot(2, 2, 2)
grid on
plot(params.fieldy, avg_results.vx_avg_time)
title('v_x vs Electric Field')
xlabel('Electric Field (V/m)')
ylabel('Velocity (m/s)')
grid off

subplot(2, 2, 3)
grid on
plot(params.fieldy, -1 * avg_results.vy_avg_time)
title('v_y vs Electric Field (drift direction)')
xlabel('Electric Field (V/m)')
ylabel('Drift Velocity (m/s)')
grid off

subplot(2, 2, 4)
grid on
plot(params.fieldy, avg_results.vz_avg_time)
title('v_z vs Electric Field')
xlabel('Electric Field (V/m)')
ylabel('Velocity (m/s)')
grid off

sgtitle('Velocity-Field Characteristics')

%% Figure 4: Time evolution at maximum field
figure(4)

fy_i = params.number_fieldy;  % Last field index
time_ps = params.time_observation / 1e-12;

subplot(2, 2, 1)
grid on
plot(time_ps, sim_results.e_avg(fy_i, :) / params.q)
title('Energy Evolution at Maximum Field')
xlabel('Time (ps)')
ylabel('Energy (eV)')
grid off

subplot(2, 2, 2)
grid on
plot(time_ps, sim_results.vx_avg(fy_i, :))
title('v_x Evolution at Maximum Field')
xlabel('Time (ps)')
ylabel('Velocity (m/s)')
grid off

subplot(2, 2, 3)
grid on
plot(time_ps, -1 * sim_results.vy_avg(fy_i, :))
title('v_y Evolution at Maximum Field')
xlabel('Time (ps)')
ylabel('Drift Velocity (m/s)')
grid off

subplot(2, 2, 4)
grid on
plot(time_ps, sim_results.vz_avg(fy_i, :))
title('v_z Evolution at Maximum Field')
xlabel('Time (ps)')
ylabel('Velocity (m/s)')
grid off

sgtitle(sprintf('Time Evolution at Field = %.2e V/m', params.fieldy(end)))


saveUniquePlot(figure(3), 'Velocity_Field_Characteristics');
saveUniquePlot(figure(4), 'Time_Evolution_MaxField');

%% Figure 5: distribution function

numDatasets_vy = size(sim_results.vy_his, 1);
numDatasets_vx = size(sim_results.vx_his, 1);
numDatasets_vz = size(sim_results.vz_his, 1);
numDatasets_e = size(sim_results.e_his, 1);

colors_vy = lines(numDatasets_vy);
colors_vx = lines(numDatasets_vx);
colors_vz = lines(numDatasets_vz);
colors_e = lines(numDatasets_e);

figure(5)

subplot(2, 2, 1)
hold on;
grid on;
for i = 1:numDatasets_vy
    current_data = squeeze(sim_results.vy_his(i,:,:));
    h = histogram(current_data,200, 'Visible', 'off','HandleVisibility', 'off');
    values = h.Values;
    edges = h.BinEdges;
    centers = edges(1:end-1) + diff(edges)/2;
    plot(centers, values, '-*', 'Color', colors_vy(i,:), 'LineWidth', 2, ...
         'DisplayName', ['Field_y = ' sprintf('%.2e', params.fieldy(i))]);
end
hold off;
title('v_y Histogram at various Field') % Changed to v_x to match your variable
xlabel('Velocity in m/s')
ylabel('velocity ditribution function')
legend('show'); % Shows which color is which dataset

subplot(2, 2, 2)
hold on;
grid on;
for i = 1:numDatasets_vx
    current_data = squeeze(sim_results.vx_his(i,:,:));
    h = histogram(current_data,200, 'Visible', 'off','HandleVisibility', 'off');
    values = h.Values;
    edges = h.BinEdges;
    centers = edges(1:end-1) + diff(edges)/2;
    plot(centers, values, '-*', 'Color', colors_vx(i,:), 'LineWidth', 2, ...
         'DisplayName', ['Field_y = ' sprintf('%.2e', params.fieldy(i))]);
end
hold off;
title('v_x Histogram at various Field') % Changed to v_x to match your variable
xlabel('Velocity in m/s')
ylabel('velocity ditribution function')
legend('show'); % Shows which color is which dataset

subplot(2, 2, 3)
hold on;
grid on;
for i = 1:numDatasets_vz
    current_data = squeeze(sim_results.vz_his(i,:,:));
    h = histogram(current_data,200, 'Visible', 'off','HandleVisibility', 'off');
    values = h.Values;
    edges = h.BinEdges;
    centers = edges(1:end-1) + diff(edges)/2;
    plot(centers, values, '-*', 'Color', colors_e(i,:), 'LineWidth', 2, ...
         'DisplayName', ['Field_y = ' sprintf('%.2e', params.fieldy(i))]);
end
hold off;
title('v_z Histogram at various Field') % Changed to v_x to match your variable
xlabel('Velocity in m/s')
ylabel('velocity ditribution function')
legend('show'); % Shows which color is which dataset

subplot(2, 2, 4)
hold on;
grid on;
for i = 1:numDatasets_e
    current_data = squeeze(sim_results.e_his(i,:,:));
    h = histogram(current_data,200, 'Visible', 'off','HandleVisibility', 'off');
    values = h.Values;
    edges = h.BinEdges;
    centers = edges(1:end-1) + diff(edges)/2;
    plot(centers, values, '-*', 'Color', colors_e(i,:), 'LineWidth', 2, ...
         'DisplayName', ['Field_y = ' sprintf('%.2e', params.fieldy(i))]);
end
hold off;
title('e Histogram at various Field') % Changed to v_x to match your variable
xlabel('Velocity in m/s')
ylabel('velocity ditribution function')
legend('show'); % Shows which color is which dataset
end