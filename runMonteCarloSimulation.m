function sim_results = runMonteCarloSimulation(params, scatter_table, scattering)
% RUNMONTECARLOSIMULATION - Execute Monte Carlo transport simulation
%
% Inputs:
%   params - Structure from initializePhysicalConstants
%   scatter_table - Cumulative scattering table from buildScatteringTable
%   scattering - Structure from calculateScatteringRates
%
% Outputs:
%   sim_results - Structure containing simulation results
%     .e_avg - Average energy vs time for each field (fieldy x time)
%     .kx_avg, .ky_avg, .kz_avg - Average k-vectors
%     .vx_avg, .vy_avg, .vz_avg - Average velocities
%     .e_history_final - Energy history for last field (time x electrons)
%     .vx_history_final, etc. - Velocity histories for last field
%
% Dependencies:
%   - drift.m (external function, must be in path)

n_electrons = params.number_electrons;
n_fields = params.number_fieldy;
n_time = length(params.time_observation);

% Preallocate result arrays
sim_results.e_avg = zeros(n_fields, n_time);
sim_results.kx_avg = zeros(n_fields, n_time);
sim_results.ky_avg = zeros(n_fields, n_time);
sim_results.kz_avg = zeros(n_fields, n_time);
sim_results.vx_avg = zeros(n_fields, n_time);
sim_results.vy_avg = zeros(n_fields, n_time);
sim_results.vz_avg = zeros(n_fields, n_time);

% delete(gcp('nocreate')); % Close existing pool
% parpool(4); % Start a new pool with 4 workers
% feature('numcores')

%precompute
fx = 0.0;
fz = 0.0;
ee_const1 = params.doping * params.q^4 * params.effective_mass_DOS;
ee_const2 = 4 * pi * params.h_cross * (params.h_cross * params.eps * params.beta)^2;
beta_sq = params.beta^2;

% Loop over electric fields
for fy_i = 1:n_fields
    fprintf('  Field iteration number: %d\n', fy_i);
    fy = params.fieldy(fy_i);
    fprintf('  Field Value (y-axis): %.2e V/m\n', fy);
    
    % Initialize electron ensemble
    ensemble = initializeElectronEnsemble(params, scattering);
    
    % Extract initial states
    energy_electrons = ensemble.energy_electrons;
    initial_valley = ensemble.initial_valley;
    kx = ensemble.kx;
    ky = ensemble.ky;
    kz = ensemble.kz;
    dte = ensemble.time_flight;
    
    % Preallocate history matrices
    e_history = zeros(n_time, n_electrons);
    kx_history = zeros(n_time, n_electrons);
    ky_history = zeros(n_time, n_electrons);
    kz_history = zeros(n_time, n_electrons);
    vx_history = zeros(n_time, n_electrons);
    vy_history = zeros(n_time, n_electrons);
    vz_history = zeros(n_time, n_electrons);
    dte_history = zeros(n_time, n_electrons);
    
    vx = zeros(1, n_electrons);
    vy = zeros(1, n_electrons);
    vz = zeros(1, n_electrons);
    
    
    % Time evolution loop
    i = 1;
    while i <= n_time
        for j = 1:2:n_electrons

            j2 = j + 1;
           % Determine drift time
            dt2_1 = min(dte(j), params.time_step);
            dt2_2 = min(dte(j2), params.time_step);
            
            % Drift step
            [nkx, nky, nkz, energy] = drift(dt2_1, initial_valley(j), ...
                kx(j), ky(j), kz(j), fx, fy, fz, ...
                params.tm1, params.tm2, params.tm3, params.hhm, ...
                energy_electrons(j), params.alpha_nonpara);
            
            kx(j) = nkx;
            ky(j) = nky;
            kz(j) = nkz;
            energy_electrons(j) = energy;
        
            [nkx, nky, nkz, energy] = drift(dt2_2, initial_valley(j2), ...
                kx(j2), ky(j2), kz(j2), fx, fy, fz, ...
                params.tm1, params.tm2, params.tm3, params.hhm, ...
                energy_electrons(j2), params.alpha_nonpara);
            
            kx(j2) = nkx;
            ky(j2) = nky;
            kz(j2) = nkz;
            energy_electrons(j2) = energy;
            
            % Scattering loop
            while dte(j) < params.time_step
                 % Calculate EE scattering

                k_diff_x = kx(j) - kx(j2); 
                k_diff_y = ky(j) - ky(j2); 
                k_diff_z = kz(j) - kz(j2);
                k_diff_sq = k_diff_x^2 + k_diff_y^2 + k_diff_z^2;
                k_diff = sqrt(k_diff_sq);

                gamma_ee = (ee_const1 * k_diff) / ...
                    (ee_const2 * (k_diff_sq + beta_sq));


                dte2_1 = dte(j);
                dte2_2 = dte(j2);

                % Determine scattering energy
                loc_1 = floor(energy_electrons(j) / params.de) + 1;
                if loc_1 == 0
                    loc_1 = 1;
                elseif loc_1 > params.energy_levels
                    loc_1 = params.energy_levels;
                end
                loc_2 = floor(energy_electrons(j2) / params.de) + 1;
                if loc_2 == 0
                    loc_2 = 1;
                elseif loc_2 > params.energy_levels
                    loc_2 = params.energy_levels;
                end

                % Select scattering mechanism
                random_sc_1 = rand();
                random_sc_2 = rand();

                m1_1 = 6;
                m1_2 = 6;

                m1_1 = find(scatter_table(:, loc_1) > random_sc_1, 1, 'first');
                if isempty(m1_1), m1_1 = 6; end
                
                m1_2 = find(scatter_table(:, loc_2) > random_sc_2, 1, 'first');
                if isempty(m1_2), m1_2 = 6; end

                %create new scatter table
                sc_1 = scatter_table(m1_1, loc_1)*scattering.max_cumu_sacttering;
                sc_2 = scatter_table(m1_2, loc_2)*scattering.max_cumu_sacttering;
                gamma_max = sc_1 + sc_2 + 2*gamma_ee;

                sc_selector= rand();

                % Apply scattering
                if (sc_selector < ((2*gamma_ee)/gamma_max))
                    old_k_x = kx(j)+kx(j2);
                    old_k_y = ky(j)+ky(j2);
                    old_k_z = kz(j)+kz(j2);

                    r1 = rand();
                    r2 = rand();

                    Qtransfer_calc_numer =  (r1)*(k_diff^2)*(params.beta^2);
                    Qtransfer_calc_denom =  (1-r1)*(k_diff^2)+(params.beta^2);
                    Qtransfer_calc_sqrt  =  sqrt(Qtransfer_calc_numer/Qtransfer_calc_denom);
                    angle_theta = acos(Qtransfer_calc_sqrt/k_diff);
                    angle_phi = 2*pi*r2;

                    %rotate co-ordinate system
                    %k_diff is the magnitude of the difference vector
                    x_prime = [k_diff_x k_diff_y k_diff_z];
                    y_prime = [-k_diff_y k_diff_x 0];
                    x_prime_norm = norm(x_prime);
                    y_prime_norm = norm(y_prime);

                    x_prime_unit = x_prime/x_prime_norm;
                    y_prime_unit = y_prime/y_prime_norm;
                    z_prime_unit = cross(x_prime_unit,y_prime_unit);

                    cos_theta = cos(angle_theta);
                    sin_theta = sin(angle_theta);
                    sin_phi = sin(angle_phi);
                    cos_phi = cos(angle_phi);

                    rotated_vector = cos_theta*x_prime_unit+ ...
                        sin_theta*sin_phi*y_prime_unit + ...
                        sin_theta*cos_phi*z_prime_unit;
                    q_v = Qtransfer_calc_sqrt*rotated_vector;

                    kxn = kx(j) + q_v(1);
                    kyn = ky(j) + q_v(2);
                    kzn = kz(j) + q_v(3);


                    sk = kxn^2 + kyn^2 + kzn^2;
                    gk = params.hhm * sk;
                    energy_electrons(j) = 2*gk/(1+sqrt(1+4*params.alpha_nonpara*gk));
                    kx(j) = kxn;
                    ky(j) = kyn;
                    kz(j) = kzn;


                    kxn = old_k_x - kx(j);
                    kyn = old_k_y - ky(j);
                    kzn = old_k_z - kz(j);

                    sk = kxn^2 + kyn^2 + kzn^2;
                    gk = params.hhm * sk;
                    energy_electrons(j2) = 2*gk/(1+sqrt(1+4*params.alpha_nonpara*gk));
                    kx(j2) = kxn;
                    ky(j2) = kyn;
                    kz(j2) = kzn;

                else
                    if (m1_1 <= 5)
                        [nenergy_electrons, nkx, nky, nkz, n_initial_valley] = ...
                            applyScattering(m1_1, energy_electrons(j), params, initial_valley(j));
                        kx(j) = nkx;
                        ky(j) = nky;
                        kz(j) = nkz;
                        energy_electrons(j) = nenergy_electrons;
                        initial_valley(j) = n_initial_valley;
                    end

                    if (m1_2 <= 5)
                        [nenergy_electrons, nkx, nky, nkz, n_initial_valley] = ...
                            applyScattering(m1_2, energy_electrons(j2), params, initial_valley(j2));
    
                        kx(j2) = nkx;
                        ky(j2) = nky;
                        kz(j2) = nkz;
                        energy_electrons(j2) = nenergy_electrons;
                        initial_valley(j2) = n_initial_valley;
                    end

                end



                % Generate new time to next scattering
                rr = rand(); %Shared
                while rr <= 1e-6
                    rr = rand();
                end
                dt3 = -1 * log(rr) / gamma_max;

                dtp_1 = params.time_step - dte2_1;
                dtp_2 = params.time_step - dte2_2;

                dt2_1 = min(dt3, dtp_1);
                dt2_2 = min(dt3, dtp_2);

                % Drift again
                [nkx, nky, nkz, nenergy_electrons] = drift(dt2_1, initial_valley(j), ...
                kx(j), ky(j), kz(j), fx, fy, fz, ...
                params.tm1, params.tm2, params.tm3, params.hhm, ...
                energy_electrons(j), params.alpha_nonpara);

                kx(j) = nkx;
                ky(j) = nky;
                kz(j) = nkz;
                energy_electrons(j) = nenergy_electrons;

                [nkx, nky, nkz, nenergy_electrons] = drift(dt2_2, initial_valley(j2), ...
                kx(j2), ky(j2), kz(j2), fx, fy, fz, ...
                params.tm1, params.tm2, params.tm3, params.hhm, ...
                energy_electrons(j2), params.alpha_nonpara);

                kx(j2) = nkx;
                ky(j2) = nky;
                kz(j2) = nkz;
                energy_electrons(j2) = nenergy_electrons;

                dte(j) = dte2_1 + dt3;
                dte(j2) = dte2_2 + dt3;
            end

            dte(j) = dte(j) - params.time_step;
            dte(j+1) = dte(j+1) - params.time_step;
            
            % Calculate velocities
            [vx(j), vy(j), vz(j)] = calculateVelocity(initial_valley(j), ...
                kx(j), ky(j), kz(j), energy_electrons(j), params);
            [vx(j+1), vy(j+1), vz(j+1)] = calculateVelocity(initial_valley(j+1), ...
                kx(j+1), ky(j+1), kz(j+1), energy_electrons(j+1), params);

            
        end
        
        % Store history
        e_history(i, :) = energy_electrons;
        kx_history(i, :) = kx;
        ky_history(i, :) = ky;
        kz_history(i, :) = kz;
        vx_history(i, :) = vx;
        vy_history(i, :) = vy;
        vz_history(i, :) = vz;
        dte_history(i,:) = dte;
        
        i = i + 1;
    end
    
    % Average over ensemble
    sim_results.e_avg(fy_i, :) = mean(e_history, 2);
    sim_results.kx_avg(fy_i, :) = mean(kx_history, 2);
    sim_results.ky_avg(fy_i, :) = mean(ky_history, 2);
    sim_results.kz_avg(fy_i, :) = mean(kz_history, 2);
    sim_results.vx_avg(fy_i, :) = mean(vx_history, 2);
    sim_results.vy_avg(fy_i, :) = mean(vy_history, 2);
    sim_results.vz_avg(fy_i, :) = mean(vz_history, 2);
    
    sim_results.vx_his(fy_i, :, :) = vx_history;
    sim_results.vy_his(fy_i, :, :) = vy_history;
    sim_results.vz_his(fy_i, :, :) = vz_history;
    sim_results.e_his(fy_i, :, :) = e_history;


end

% Store final field history for detailed plotting
sim_results.e_history_final = e_history;
sim_results.vx_history_final = vx_history;
sim_results.vy_history_final = vy_history;
sim_results.vz_history_final = vz_history;
sim_results.dte_history_final = dte_history;

end

%% Local helper function: applyScattering
function [new_energy, new_kx, new_ky, new_kz, new_valley] = ...
    applyScattering(scatter_type, energy, params, valley)
% APPLYSCATTERING - Apply scattering mechanism to electron state
% EXACTLY matches monolithic code logic
%
% Inputs:
%   scatter_type - Integer 1-5 indicating scattering mechanism
%   energy - Current electron energy
%   params - Parameter structure
%   valley - Current valley (1, 2, or 3)
%
% Outputs:
%   new_energy - Energy after scattering
%   new_kx, new_ky, new_kz - k-vector components after scattering
%   new_valley - Valley after scattering (may change for intervalley)

new_valley = valley;
new_energy = energy;

switch scatter_type
    case 1  % Acoustic scattering
        new_energy = energy;
        rknew = params.smh * sqrt(new_energy * (1 + params.alpha_nonpara * new_energy));
        phi = 2 * pi * rand();
        ct = 1 - 2 * rand();
        st = sqrt(1 - ct^2);
        new_kx = rknew * st * cos(phi);
        new_ky = rknew * st * sin(phi);
        new_kz = rknew * ct;
        
    case 2  % f-valley emission
        new_energy = energy - params.w0_f - params.delta_fi_zero_f;
        rknew = params.smh * sqrt(new_energy * (1 + params.alpha_nonpara * new_energy));
        phi = 2 * pi * rand();
        ct = 1 - 2 * rand();
        st = sqrt(1 - ct^2);
        new_kx = rknew * st * cos(phi);
        new_ky = rknew * st * sin(phi);
        new_kz = rknew * ct;
        % Valley transition AFTER k-vector generation (critical for rand sequence!)
        rr = rand();
        if valley == 1
            if rr <= 0.5
                new_valley = 2;
            else
                new_valley = 3;
            end
        elseif valley == 2
            if rr <= 0.5
                new_valley = 1;
            else
                new_valley = 3;
            end
        elseif valley == 3
            if rr <= 0.5
                new_valley = 1;
            else
                new_valley = 2;
            end
        end
        
    case 3  % f-valley absorption
        new_energy = energy + params.w0_f - params.delta_fi_zero_f;
        rknew = params.smh * sqrt(new_energy * (1 + params.alpha_nonpara * new_energy));
        phi = 2 * pi * rand();
        ct = 1 - 2 * rand();
        st = sqrt(1 - ct^2);
        new_kx = rknew * st * cos(phi);
        new_ky = rknew * st * sin(phi);
        new_kz = rknew * ct;
        % Valley transition AFTER k-vector generation (critical for rand sequence!)
        rr = rand();
        if valley == 1
            if rr <= 0.5
                new_valley = 2;
            else
                new_valley = 3;
            end
        elseif valley == 2
            if rr <= 0.5
                new_valley = 1;
            else
                new_valley = 3;
            end
        elseif valley == 3
            if rr <= 0.5
                new_valley = 1;
            else
                new_valley = 2;
            end
        end
        
    case 4  % g-valley emission
        new_energy = energy - params.w0_g - params.delta_fi_zero_g;
        rknew = params.smh * sqrt(new_energy * (1 + params.alpha_nonpara * new_energy));
        phi = 2 * pi * rand();
        ct = 1 - 2 * rand();
        st = sqrt(1 - ct^2);
        new_kx = rknew * st * cos(phi);
        new_ky = rknew * st * sin(phi);
        new_kz = rknew * ct;
        % No valley change for g-type scattering
        
    case 5  % g-valley absorption
        new_energy = energy + params.w0_g - params.delta_fi_zero_g;
        rknew = params.smh * sqrt(new_energy * (1 + params.alpha_nonpara * new_energy));
        phi = 2 * pi * rand();
        ct = 1 - 2 * rand();
        st = sqrt(1 - ct^2);
        new_kx = rknew * st * cos(phi);
        new_ky = rknew * st * sin(phi);
        new_kz = rknew * ct;
        % No valley change for g-type scattering
        
    otherwise
        % Monolithic code: does nothing except a=1
        % Energy stays the same, k-vectors are NOT recalculated
        % Return current energy and DO NOT generate new k-vectors
        new_kx = NaN;  % Signal that k-vectors should not be updated
        new_ky = NaN;
        new_kz = NaN;
end

end

%% Local helper function: randomValleyTransition
function new_valley = randomValleyTransition(current_valley)
% RANDOMVALLEYTRANSITION - Randomly select new valley (equiprobable)
%
% For f-type scattering, electron transitions to one of the other two valleys

rr = rand();

if current_valley == 1
    if rr <= 0.5
        new_valley = 2;
    else
        new_valley = 3;
    end
elseif current_valley == 2
    if rr <= 0.5
        new_valley = 1;
    else
        new_valley = 3;
    end
else  % current_valley == 3
    if rr <= 0.5
        new_valley = 1;
    else
        new_valley = 2;
    end
end

end

%% Local helper function: calculateVelocity
function [vx, vy, vz] = calculateVelocity(valley, kx, ky, kz, energy, params)
% CALCULATEVELOCITY - Compute velocity components from k-vector and valley
%
% Inputs:
%   valley - Valley index (1, 2, or 3)
%   kx, ky, kz - Wave vector components
%   energy - Electron energy
%   params - Parameter structure
%
% Outputs:
%   vx, vy, vz - Velocity components

denom = 1 + 2 * params.alpha_nonpara * energy;

if valley == 1
    vx = params.hm1 * kx / denom;
    vy = params.hm2 * ky / denom;
    vz = params.hm3 * kz / denom;
elseif valley == 2
    vx = params.hm2 * kx / denom;
    vy = params.hm1 * ky / denom;
    vz = params.hm3 * kz / denom;
else  % valley == 3
    vx = params.hm3 * kx / denom;
    vy = params.hm2 * ky / denom;
    vz = params.hm1 * kz / denom;
end

end