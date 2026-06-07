clear; clc; close all;
%% 2D Axial-Radial Water Heater Tank Simulation (FVM)

grid_sizer = [60, 80, 100]; % change grid size for r-coordinate
grid_sizeh = [100, 400, 1000]; % change grid size for z-coordinate
L2_error = zeros(length(grid_sizer), length(grid_sizeh));

for kit = 1:length(grid_sizer)
%% Parameters
H = 1.15;        % Height of tank [m]
D_outer = 0.44; % Outer Diameter of tank wall [m]
D_inner = 0.4; % Inner Diameter of tank wall [m]
R_outer = D_outer/2;    % Outer Radius of tank wall [m]
R_inner = D_inner/2;    % Inner radius of tank wall [m]
Insulation_t = 0.012832;    % Insulation thickness
Insulation_K = 0.0516342;   % Insulation Thermal conductivity [W/m-K]
tank_k = 45;    % tank wall Thermal conductivity [W/m-K]
R = R_inner;   % Inner radius [m] for grid point operation

%% Simulation Settings
Nr = grid_sizer(kit);         % Grid points in radial direction
Nz = grid_sizeh(kit);         % Grid points in axial direction
dr = R / (Nr-1); % Grid Spacing in radial direction
dz = H / (Nz-1); % Grid Spacing in axial direction
dt1 = 1;        % 20 Time step for soak Period [s]
dt2 = 0.001;      % Time step for predraw Period [s]
r = (0:Nr-1)*dr;

% Define operational periods (in seconds or hours)
% Total simulation time is 1 hr 
soak_start = 0; % Start soak after 0 sec.
soak_duration = 3600; % Soak for 1 hour
predraw_start = 3601; % Start predraw after 1 hour
predraw_duration = 0; % 300 Predraw for 0 min
DrawingPeriod = 0; % Drawing for 0 min

ntime1 = soak_duration; % simulation time for soak period
ntime2 = predraw_duration; % simulation time for predraw period
nt1 = floor(ntime1/dt1); % simulation time steps for soak period
nt2 = floor(ntime2/dt2); % simulation time steps for predraw period
nt = nt1 + nt2; % Total simulation time steps

% convergence criteria
max_iter = 100;   % Maximum iterations
tol = 1e-4;         % Convergence tolerance

%% Water and Air Properties (constant)
% alpha = 0.143e-6*1;     % *1.6Thermal diffusivity [m^2/s]
k = 0.6; % Thermal conductivity [W/m.K]
rho = 998.2;            % Density [kg/m^3]
cp = 4182;            % Specific heat [J/kg.K]
alpha = k/(rho * cp); % Thermal diffusivity [m^2/s]
beta = 0.00021;       % Thermal expansion [1/K]
g = 9.81;             % Gravity [m/s^2]
v1 = 1.0035e-06; v2 = 15.353e-06; % Kinematic Viscosity [m^2/s]
Pr1 = 7.0092; Pr2 = 0.7335; % Prandtl number
kin = 0.598; kout = 0.0455; % Thermal conductivity [W/m-K]

w_in = 0.01994;

%% Heater specs
% Predefine heater zones
qgen = zeros(Nr, Nz);
% Heater length and width
Heater_length = 0.165;
Heater_width = 0.03;
% Bottom heater ~ 0.3m from bottom
heater_bot_pos = 0.3;
j_bot = round(heater_bot_pos / dz);
% Top heater ~ 0.8m from bottom
heater_top_pos = 0.8;
j_top = round(heater_top_pos / dz);
% Bottom thermistor ~ 0.5m from bottom
thermistor_bot_pos = 0.5;
thermistor_bot = round(thermistor_bot_pos / dz);
% Top heater ~ 1.0m from bottom
thermistor_top_pos = 1.00;
thermistor_top = round(thermistor_top_pos / dz);
% length and width position of the heating element
len = round(Heater_length / dr);
heater_rad = round(Heater_width / dz);
i_center = round(Nr/4);
q_heater = 4500; % Power per heater [W]
% volume_heated = length(1:heater_rad)*length(1:len)*dz*dr;
volume_heated = (Heater_length*(Heater_width/2)^2*pi);
q_vols = q_heater / (volume_heated); % Volumetric heat rate

%% Control thresholds
% Upper Controller variables
T_upper_setPoint = 324.15; % 51°C
hysteresis = 2; % 2°C
T_upper_setPoint_Offset = T_upper_setPoint - hysteresis;
T_upper_differential = 5; % 5°C
% Lower controller variables
T_lower_setPoint = 323.15; % 50°C
T_lower_setPoint_Offset = T_lower_setPoint - hysteresis;
T_lower_differential = 7; % 7°C
% Control switch default
heater_top_on = false;
heater_bot_on = false;

%% Temperature fields
Tref = 303.15;   % Reference ambient temp
% Temperature gradient
T_low = 303.15;     % (30°C)
T_high = 323.15;    % (50°C)
boundaryPoint = 0.1502;
j_boundary = round(boundaryPoint / dz);% Index separating the 0.15 m height
T = zeros(Nr, Nz);
T(1:Nr, 1:j_boundary) = T_low;
T(1:Nr, j_boundary+1:Nz) = T_high;

Tnew = T;
T_inlet = 293.15; % inlet temperature from supply

%% Velocity field
u = zeros(Nr, Nz); % Radial velocity
w = zeros(Nr, Nz); % Axial velocity
p = ones(Nr, Nz);   % Pressure

%% Assign the geometry radii and thermal conductivities
ri = R_inner; % inner radius [m]
r2 = R_inner + Insulation_t; % insulation layer radius [m]
ro = R_outer; % outer radius [m]
ki = tank_k; ko = tank_k; % Thermal conductivities (inner and outer Tank) [W/m-K]
k2 = Insulation_K; % Thermal conductivity (insulation layer) [W/m-K]

%% To compute the heat transfer coefficients
Ts = (mean(mean(T)) + Tref)/2; 
Tf1 = (mean(mean(T)) + Ts)/2; 
Tf2 = (Tref + Ts)/2;
% Thermal expansion Coefficient
Betavalue1 = ThermalCoeff(Tf1); % water
Betavalue2 = 1/Tf2; % air
% Grashof and Rayleigh Numbers
Gr1 = g*Betavalue1*(mean(mean(T)) - Ts)*dz^3/v1^2;
Gr2 = g*Betavalue2*(Ts - Tref)*dz^3/v2^2;
Ra1 = Gr1 * Pr1; Ra2 = Gr2 * Pr2;
% Churchill Correlation for Nusselt Number
Nu1 = (0.825 + 0.387*Ra1^(1/6)/(1+(0.492/Pr1)^(9/16))^(8/27))^2;
Nu2 = (0.825 + 0.387*Ra2^(1/6)/(1+(0.492/Pr2)^(9/16))^(8/27))^2;
hi = Nu1*kin/dz; ho = Nu2*kout/dz;

% Overall Heat transfer coefficient
U = 1/((r2/ri)*(1/hi) + log(r2/ri)*r2/(ki) + log(ro/r2)*ro/(k2) + (1/ho));
heff = U;

% Thermocouple sensors in three locations
sensor_heights = [1.1, 0.5, 0.15];  % in meters
sensor_z_indices = round(sensor_heights / dz);  % Convert to grid points
num_sensors = length(sensor_z_indices);
sensor_log = zeros(nt, num_sensors);

% Draw variables
is_drawing = false;
% Operational mode tracking
current_mode = "Normal";
operational_mode = strings(nt,1);

%% Main loop
for t = 1:nt

     % ===== Time handling =====
    if t <= nt1
        dt = dt1;
        current_time = t * dt;
    else
        dt = dt2;
        current_time = soak_duration + (t - nt1) * dt;
    end

    % ===== Mode selection =====
    if current_time <= soak_start + soak_duration
        current_mode = "Soak";
        is_drawing = false;

    elseif current_time <= predraw_start + DrawingPeriod
        current_mode = "Draw";
        is_drawing = true;

    elseif current_time <= predraw_start + predraw_duration
        current_mode = "Recovery";
        is_drawing = false;

    else
        current_mode = "Normal";
        is_drawing = true;
    end

    operational_mode(t) = current_mode;

    % ===== Heater control =====
    % Heater control temperature
    T_top_avg_UT = mean(Tnew(:,thermistor_top)); % Upper thermistor
    T_bot_avg_LT = mean(Tnew(:,thermistor_bot)); % Lower thermistor

    heater_top_on = false;
    heater_bot_on = false;

    if ~strcmp(current_mode, "Soak")

        Tupper = T_upper_setPoint - T_upper_differential;
        Tlower = T_lower_setPoint - T_lower_differential;

        if T_top_avg_UT < Tupper
            heater_top_on = true;

        elseif T_top_avg_UT >= T_upper_setPoint_Offset

            if T_bot_avg_LT < Tlower
                heater_bot_on = true;
            else
                heater_bot_on = false;
            end
        end
    end

    % ===== Heat generation =====
    qgen(:) = 0;

    if heater_bot_on
        qgen(:, j_bot:j_bot+heater_rad+1) = ...
            q_vols * (1 - exp(-(current_time - soak_duration)/50));
    end

    if heater_top_on
        qgen(:, j_top:j_top+heater_rad+1) = ...
            q_vols * (1 - exp(-(current_time - soak_duration)/50));
    end

 % Store old values 
    u_star = u;
    w_star = w;
    T_old = T;

%% ==========================================================
%% FVM VELOCITY / PRESSURE BLOCK
%% ==========================================================

if strcmp(current_mode, "Soak")

    u(:,:) = 0;
    w(:,:) = 0;

else

    u_star = u;
    w_star = w;

    % ==========================================================
    % 1. FVM MOMENTUM PREDICTOR
    % ==========================================================
    for i = 2:Nr-1

        ri = max(r(i), 1.0e-12);
        rw = max(r(i) - 0.5*dr, 0.0);
        re = r(i) + 0.5*dr;

        % Axisymmetric control-volume geometry per radian.
        % The 2*pi factor is common and cancels out.
        Ae = 2*pi*re*dz;      % east radial face area
        Aw = 2*pi*rw*dz;      % west radial face area
        An = 2*pi*ri*dr;      % north axial face area
        As = 2*pi*ri*dr;      % south axial face area
        Vp = 2*pi*ri*dr*dz;   % cell volume per radian

        for j = 2:Nz-1

            % --------------------------------------------------
            % Face velocities
            % --------------------------------------------------
            ue = 0.5*(u(i,j) + u(i+1,j));
            uw = 0.5*(u(i,j) + u(i-1,j));
            wn = 0.5*(w(i,j) + w(i,j+1));
            ws = 0.5*(w(i,j) + w(i,j-1));

            Fe = ue*Ae;
            Fw = uw*Aw;
            Fn = wn*An;
            Fs = ws*As;

            % ==================================================
            % Radial momentum equation for u
            % ==================================================
            if Fe >= 0
                uE = u(i,j);
            else
                uE = u(i+1,j);
            end

            if Fw >= 0
                uW = u(i-1,j);
            else
                uW = u(i,j);
            end

            if Fn >= 0
                uN = u(i,j);
            else
                uN = u(i,j+1);
            end

            if Fs >= 0
                uS = u(i,j-1);
            else
                uS = u(i,j);
            end

            conv_u = (Fe*uE - Fw*uW + Fn*uN - Fs*uS)/Vp;

            diff_u = v1/Vp*( ...
                Ae*(u(i+1,j) - u(i,j))/dr - ...
                Aw*(u(i,j) - u(i-1,j))/dr + ...
                An*(u(i,j+1) - u(i,j))/dz - ...
                As*(u(i,j) - u(i,j-1))/dz );

            % Cylindrical radial-momentum correction term
            cyl_u = -v1*u(i,j)/(ri^2);

            u_star(i,j) = u(i,j) + dt*(-conv_u + diff_u + cyl_u);

            % ==================================================
            % Axial momentum equation for w
            % ==================================================
            if Fe >= 0
                wE = w(i,j);
            else
                wE = w(i+1,j);
            end

            if Fw >= 0
                wW = w(i-1,j);
            else
                wW = w(i,j);
            end

            if Fn >= 0
                wN = w(i,j);
            else
                wN = w(i,j+1);
            end

            if Fs >= 0
                wS = w(i,j-1);
            else
                wS = w(i,j);
            end

            conv_w = (Fe*wE - Fw*wW + Fn*wN - Fs*wS)/Vp;

            diff_w = v1/Vp*( ...
                Ae*(w(i+1,j) - w(i,j))/dr - ...
                Aw*(w(i,j) - w(i-1,j))/dr + ...
                An*(w(i,j+1) - w(i,j))/dz - ...
                As*(w(i,j) - w(i,j-1))/dz );

            buoy = g*beta*(T(i,j) - 301.15);

            w_star(i,j) = w(i,j) + dt*(-conv_w + diff_w + buoy);
        end
    end

    % ==========================================================
    % Boundary conditions for predicted velocity
    % ==========================================================
    if is_drawing

        % Axis r = 0
        u_star(1,:) = 0;
        w_star(1,:) = w_star(2,:);

        % Outer wall r = R
        u_star(Nr,:) = 0;
        w_star(Nr,:) = 0;

        % Bottom inlet
        u_star(:,1) = 0;
        w_star(:,1) = w_in;

        % Top outlet
        u_star(:,Nz) = u_star(:,Nz-1);
        w_star(:,Nz) = w_star(:,Nz-1);

    else

        % Axis r = 0
        u_star(1,:) = 0;
        w_star(1,:) = w_star(2,:);

        % Outer wall r = R
        u_star(Nr,:) = 0;
        w_star(Nr,:) = 0;

        % Closed bottom and top
        u_star(:,1) = 0;
        w_star(:,1) = 0;
        u_star(:,Nz) = 0;
        w_star(:,Nz) = 0;
    end

    % ==========================================================
    % 2. FVM PRESSURE CORRECTION
    % ==========================================================
    p_corr = zeros(Nr,Nz);
    omega = 1.7; 

    for iter = 1:max_iter

        max_div = 0;

        for i = 2:Nr-1

            ri = max(r(i), 1.0e-12);
            rw = max(r(i) - 0.5*dr, 0.0);
            re = r(i) + 0.5*dr;

            Ae = 2*pi*re*dz;
            Aw = 2*pi*rw*dz;
            An = 2*pi*ri*dr;
            As = 2*pi*ri*dr;
            Vp = 2*pi*ri*dr*dz;

            % Pressure correction diffusion coefficients
            aE = Ae/dr;
            aW = Aw/dr;
            aN = An/dz;
            aS = As/dz;
            aP = aE + aW + aN + aS;

            for j = 2:Nz-1

                ue = 0.5*(u_star(i,j) + u_star(i+1,j));
                uw = 0.5*(u_star(i,j) + u_star(i-1,j));
                wn = 0.5*(w_star(i,j) + w_star(i,j+1));
                ws = 0.5*(w_star(i,j) + w_star(i,j-1));

                div_star = (ue*Ae - uw*Aw + wn*An - ws*As)/Vp;
                rhs = (rho/dt)*div_star*Vp;

                p_new = ( ...
                    aE*p_corr(i+1,j) + aW*p_corr(i-1,j) + ...
                    aN*p_corr(i,j+1) + aS*p_corr(i,j-1) - rhs )/aP;

                p_corr(i,j) = (1 - omega)*p_corr(i,j) + omega*p_new;

                max_div = max(max_div, abs(div_star));
            end
        end

        % Pressure correction boundary conditions
        p_corr(1,:)  = p_corr(2,:);      % axis
        p_corr(Nr,:) = p_corr(Nr-1,:);   % outer wall

        if is_drawing
            p_corr(:,1)  = p_corr(:,2);  % inlet
            p_corr(:,Nz) = 0;            % outlet reference
        else
            p_corr(:,1)  = p_corr(:,2);      % bottom zero gradient
            p_corr(:,Nz) = p_corr(:,Nz-1);   % top zero gradient
        end

        residual = max_div;
        if residual < tol
            break;
        end
    end

    % ==========================================================
    % 3. FVM VELOCITY CORRECTION
    % ==========================================================
    for i = 2:Nr-1
        for j = 2:Nz-1

            dpdr = (p_corr(i+1,j) - p_corr(i-1,j))/(2*dr);
            dpdz = (p_corr(i,j+1) - p_corr(i,j-1))/(2*dz);

            u(i,j) = u_star(i,j) - (dt/rho)*dpdr;
            w(i,j) = w_star(i,j) - (dt/rho)*dpdz;
        end
    end

    % Pressure update
    p = p + 0.3*p_corr;

    % Reapply velocity boundary conditions
    if is_drawing

        % Axis r = 0
        u(1,:) = 0;
        w(1,:) = w(2,:);

        % Outer wall r = R
        u(Nr,:) = 0;
        w(Nr,:) = 0;

        % Bottom inlet
        u(:,1) = 0;
        w(:,1) = w_in;

        % Top outlet
        u(:,Nz) = u(:,Nz-1);
        w(:,Nz) = w(:,Nz-1);

    else

        % Axis r = 0
        u(1,:) = 0;
        w(1,:) = w(2,:);

        % Outer wall r = R
        u(Nr,:) = 0;
        w(Nr,:) = 0;

        % Closed bottom and top
        u(:,1) = 0;
        w(:,1) = 0;
        u(:,Nz) = 0;
        w(:,Nz) = 0;
    end
end


%% ==========================================================
%% FVM TEMPERATURE UPDATE
%% ==========================================================

Tnew = T;

for i = 2:Nr-1

    ri = max(r(i), 1.0e-12);
    rw = max(r(i) - 0.5*dr, 0.0);
    re = r(i) + 0.5*dr;

    Ae = 2*pi*re*dz;
    Aw = 2*pi*rw*dz;
    An = 2*pi*ri*dr;
    As = 2*pi*ri*dr;
    Vp = 2*pi*ri*dr*dz;

    for j = 2:Nz-1

        % Face velocities
        ue = 0.5*(u(i,j) + u(i+1,j));
        uw = 0.5*(u(i,j) + u(i-1,j));
        wn = 0.5*(w(i,j) + w(i,j+1));
        ws = 0.5*(w(i,j) + w(i,j-1));

        Fe = ue*Ae;
        Fw = uw*Aw;
        Fn = wn*An;
        Fs = ws*As;

        % Upwind temperature at east face
        if Fe >= 0
            Te = T(i,j);
        else
            Te = T(i+1,j);
        end

        % Upwind temperature at west face
        if Fw >= 0
            Tw = T(i-1,j);
        else
            Tw = T(i,j);
        end

        % Upwind temperature at north face
        if Fn >= 0
            Tn = T(i,j);
        else
            Tn = T(i,j+1);
        end

        % Upwind temperature at south face
        if Fs >= 0
            Ts = T(i,j-1);
        else
            Ts = T(i,j);
        end

        conv_T = (Fe*Te - Fw*Tw + Fn*Tn - Fs*Ts)/Vp;

        diff_T = alpha/Vp*( ...
            Ae*(T(i+1,j) - T(i,j))/dr - ...
            Aw*(T(i,j) - T(i-1,j))/dr + ...
            An*(T(i,j+1) - T(i,j))/dz - ...
            As*(T(i,j) - T(i,j-1))/dz );

        source_T = qgen(i,j)/(rho*cp); % heat source  

        Tnew(i,j) = T(i,j) + dt*(-conv_T + diff_T + source_T);
    end
end

% ==========================================================
% Temperature boundary conditions
% ==========================================================

% Axis r = 0: symmetry
Tnew(1,:) = Tnew(2,:);

% Outer wall r = R: convective heat loss
Bi_local = heff*dr/k;
Tnew(Nr,:) = (Tnew(Nr-1,:) + Bi_local*Tref)/(1 + Bi_local);

if is_drawing

    % Bottom inlet temperature
    Tnew(:,1) = T_inlet;

    % Top outlet: zero axial gradient
    Tnew(:,Nz) = Tnew(:,Nz-1);

else

    % Closed tank: zero axial heat flux at bottom and top
    Tnew(:,1)  = Tnew(:,2);
    Tnew(:,Nz) = Tnew(:,Nz-1);
end

% Update temperature field
T = Tnew;

     
    for s = 1:num_sensors
        j = sensor_z_indices(s);
        % Record average temperature across radius at this height
        sensor_log(t, s) = mean(T(:, j));
    end

  % =========================
    % 7. Monitor divergence
    % =========================
    if mod(t, 100)==0
        maxDiv = 0;
        for i = 2:Nr-1
            for j = 2:Nz-1
                div = (u(i+1,j)-u(i-1,j))/(2*dr) + ...
                      (w(i,j+1)-w(i,j-1))/(2*dz);
                maxDiv = max(maxDiv, abs(div));
            end
        end
            
     du = max(abs(u(:)-u_star(:)));
     dw = max(abs(w(:)-w_star(:)));
                
        fprintf(['Time step: %d, Max changes: du=%.2e, dw=%.2e,' ...
            'continuity = %.2e\n'], t, du, dw, maxDiv);
                        
    end
   
   % Update for next time step
    T = Tnew;
    
   % Plot 
%     if mod(t,20)==0
%         HD = (linspace(0,H,Nz));
%         RD = linspace(0,R,Nr);
%          contourf(RD, HD, flipud(rot90(T)), 20, 'EdgeColor', 'none', ...
%              'LevelStep', 100);
%         cmap = jet(256);        
%         cmap = cmap(1:230, :);  
%         colormap(cmap)
%         colorbar;
%         hold on;  
%     
%         title(["During",current_mode,"Period","Temperature at t = ", ...
%             num2str(current_time), " s", ]);
%         xlabel("Radius (m)"); ylabel("Height (m)");
%         drawnow;
%         hold off;
%     end
end

data = load("bottomtempsens.txt");
data2 = load("middletempsens.txt");
data3 = load("toptempsens.txt");

Ti1 = data(:,2);
Ti2 = data2(:,2);
Ti3 = data3(:,2);
T_ref = [Ti3 Ti2 Ti1];

% L2-norm
L2 = zeros(3,1);
for j = 1:3
T_num_profile = sensor_log(:,j);
T_ref_profile = T_ref(:,j);
error_profile = abs(T_num_profile - T_ref_profile);
L2(j) = norm(error_profile)/sqrt(Nz);
end
for i = 1:3
L2_error(kit,i) = L2(i);
end

end


%% Final Visualization
% =========================
% Visualization L2 Norm and Temperature profile
% =========================
h = [H/100; H/400; H/1000];
figure;
loglog(h, L2_error(:,3), '-o', 'LineWidth', 2, 'MarkerSize', 7);
hold on;
loglog(h, L2_error(:,2), '-s', 'LineWidth', 2, 'MarkerSize', 7);
loglog(h, L2_error(:,1), '-^', 'LineWidth', 2, 'MarkerSize', 7);

grid on;
xlabel('Grid spacing, dz');
ylabel('L_2 norm');
% title('Grid Convergence of L_2 Error at Three Tank Heights');

legend('Bottom location', 'Middle location', 'Top location', ...
       'Location', 'best');

set(gca, 'FontSize', 12);

HD = (linspace(0,H,Nz));
RD = linspace(0,R,Nr);

figure;
subplot(2,1,1);
contourf(RD, HD, flipud(rot90(T)), 20, 'EdgeColor', 'none', ...
    'LevelStep', 100);
cmap = jet(256);        % get full jet colormap
cmap = cmap(1:230, :);  % remove top ~15% (deep red)
colormap(cmap)
colorbar;
title('Final Temperature Distribution (FVM)');
xlabel('Radial Position (m)');
ylabel('Axial Position (m)');
zf = linspace(0,H,Nz); df = mean(T,1);

subplot(2,1,2);
plot(zf, df, 'b-', 'LineWidth', 2);
title('Average Temperature Profile (FVM)');
xlabel('Axial Position (m)');
ylabel('Temperature (°C)');
grid on;

figure;
hold on;
m = zeros(nt, 1);
for i =1:nt
    if i <= nt1
        m(i) = i*dt1;
    else
        m(i) = soak_duration + (i-nt1)*dt2;
    end
end
for s = 1:num_sensors
    plot(m, sensor_log(:,s), 'DisplayName', ...
        ['MATLAB (FVM) TC',num2str(s), ' at z = ', ...
        num2str(sensor_heights(s)), ' m'], 'LineWidth', 2.5);
end

data = load("bottomtempsens.txt");
data2 = load("middletempsens.txt");
data3 = load("toptempsens.txt");
ti = data(:,3);
Ti1 = data(:,2);
Ti2 = data2(:,2);
Ti3 = data3(:,2);

plot(ti, Ti3, 'DisplayName', 'ANSYS TC 1 at z = 1.1 m')
plot(ti, Ti2, 'DisplayName', 'ANSYS TC 2 at z = 0.5 m')
plot(ti, Ti1, 'DisplayName', 'ANSYS TC 3 at z = 0.15 m')

xlabel('Time (s)');
ylabel('Temperature (K)');
title('Sensor Temperature Readings Over Time');
legend("Location", "best");
grid on;
hold off;