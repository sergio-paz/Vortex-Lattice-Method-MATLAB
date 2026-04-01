% =========================================================================
%          Aerodynamics: Vortex Lattice Method (VLM)
%                     Sergio Paz Garcia
% =========================================================================

%% Initialisation
clear; close all; clc
format long


%% Parameter Definition
alpha_array = [-2.0, 0.0, 2.0, 5.0, 10.0];

for v = 1:length(alpha_array)
    U_inf = 1.0;                            % Free-stream velocity
    alpha = deg2rad(alpha_array(v));        % Angle of attack [rad]
    lambda = 0.5;                           % Taper ratio
    aspect_ratio = 13;                      % Aspect ratio
    sweep_angle = deg2rad(22.5);            % Sweep angle (at quarter-chord)
    epsilon = deg2rad(-1.0);                % Twist angle / Washout [rad]
    S = 1;                                  % Wing reference area
    span = sqrt(aspect_ratio * S);          % Wing span (b)
    
    N_y = 10;                               % Number of spanwise panels per half-wing
    N_x = 1;                                % Number of chordwise panels
    
    % Chord definitions
    root_chord = S / (0.5 * span * (1 - lambda) + lambda * span);
    tip_chord = root_chord * lambda;
    mean_geometric_chord = root_chord * 0.5 * (1 + lambda);
    mean_aerodynamic_chord = (2/3) * root_chord * (1 + lambda + lambda^2) / (1 + lambda);
    
    % Aerodynamic centre coordinates
    X_ac = 0.25 * root_chord + tan(sweep_angle) * (0.5 * span * (1 + 2 * lambda) / (3 * (1 + lambda)));
    Y_ac = 0.5 * span * (1 + 2 * lambda) / (3 * (1 + lambda));


    %% Wing Geometry Generation
    % L14 = Quarter-chord line, LE = Leading Edge, L34 = Three-quarter-chord, TE = Trailing Edge
    L14_Root = [0.25 * root_chord, 0];
    L14_Tip  = [0.25 * root_chord + (span / 2) * tan(sweep_angle), span / 2];
    
    LE_Root  = [0, 0];
    LE_Tip   = [L14_Tip(1) - 0.25 * tip_chord, span / 2];
    
    L34_Root = [0.75 * root_chord, 0];
    L34_Tip  = [L14_Tip(1) + 0.5 * tip_chord, span / 2];
    
    TE_Root  = [1 * root_chord, 0];
    TE_Tip   = [L14_Tip(1) + 0.75 * tip_chord, span / 2];
    
    % Calculate sweep angles for each key line
    sweep_angles = [atan(LE_Tip(1) / (span / 2)), ...
                    sweep_angle, ...
                    atan((L34_Tip(1) - L34_Root(1)) / (span / 2)), ...
                    atan((TE_Tip(1) - TE_Root(1)) / (span / 2))];


    %% Plotting the Wing Planform
    hold on
    set(gca, 'XDir', 'normal', 'YDir', 'reverse') % Standard aerodynamic view
    
    % Leading edge
    plot([LE_Root(2), LE_Tip(2)], [LE_Root(1), LE_Tip(1)], 'k-', 'LineWidth', 2)
    plot([-LE_Root(2), -LE_Tip(2)], [LE_Root(1), LE_Tip(1)], 'k-', 'LineWidth', 2)
    % Quarter-chord line
    plot([L14_Root(2), L14_Tip(2)], [L14_Root(1), L14_Tip(1)], 'k--', 'LineWidth', 2)
    plot([-L14_Root(2), -L14_Tip(2)], [L14_Root(1), L14_Tip(1)], 'k--', 'LineWidth', 2)
    % Three-quarter-chord line
    plot([L34_Root(2), L34_Tip(2)], [L34_Root(1), L34_Tip(1)], 'k--', 'LineWidth', 2)
    plot([-L34_Root(2), -L34_Tip(2)], [L34_Root(1), L34_Tip(1)], 'k--', 'LineWidth', 2)
    % Trailing edge
    plot([TE_Root(2), TE_Tip(2)], [TE_Root(1), TE_Tip(1)], 'k-', 'LineWidth', 2)
    plot([-TE_Root(2), -TE_Tip(2)], [TE_Root(1), TE_Tip(1)], 'k-', 'LineWidth', 2)
    % Wing tips
    plot([TE_Tip(2), LE_Tip(2)], [TE_Tip(1), LE_Tip(1)], 'k-', 'LineWidth', 2)
    plot([-TE_Tip(2), -LE_Tip(2)], [TE_Tip(1), LE_Tip(1)], 'k-', 'LineWidth', 2)
    axis equal
    hold off


    %% Discretisation and Meshing
    panel_width = (span / 2) / N_y;
    y_nodes = zeros(1, N_y + 1);
    
    for i = 0:N_y
        y_nodes(i + 1) = i * panel_width;
    end
    
    le_nodes = zeros(1, N_y + 1);
    te_nodes = zeros(1, N_y + 1);
    
    for i = 0:N_y
        le_nodes(i + 1) = y_nodes(i + 1) * tan(sweep_angles(1));
        te_nodes(i + 1) = root_chord + y_nodes(i + 1) * tan(sweep_angles(4));
    end
    
    % Plotting the panel mesh
    hold on
    set(gca, 'XDir', 'normal', 'YDir', 'reverse')
    
    % Nodes representation
    plot(y_nodes, le_nodes, 'or')
    plot(-y_nodes, le_nodes, 'or')
    plot(y_nodes, te_nodes, 'ob')
    plot(-y_nodes, te_nodes, 'ob')
    
    % Panel boundaries
    for i = 1:N_y + 1
        x_coords = [y_nodes(i), y_nodes(i)];
        y_coords = [te_nodes(i), le_nodes(i)];
        plot(x_coords, y_coords, 'k--')
        plot(-x_coords, y_coords, 'k--')
    end
    axis equal
    

    %% Collocation and Vortex Points Setup
    % Collocation points (Control points at 3/4 chord of each panel)
    control_points = zeros(2, N_y);
    for i = 1:N_y
        control_points(1, i) = (y_nodes(i) + y_nodes(i + 1)) * 0.5;
        control_points(2, i) = (y_nodes(i) + y_nodes(i + 1)) * 0.5 * tan(sweep_angles(3)) + 0.75 * root_chord;
    end
    
    % Plot collocation points
    hold on
    plot(control_points(1, :), control_points(2, :), 'om')
    plot(-control_points(1, :), control_points(2, :), 'om')
    
    % Vortex points (Bound vortex at 1/4 chord of each panel)
    vortex_points = zeros(2, N_y + 1);
    for i = 1:N_y + 1
        vortex_points(1, i) = y_nodes(i);
        vortex_points(2, i) = y_nodes(i) * tan(sweep_angles(2)) + 0.25 * root_chord;
    end
    
    % Plot vortex points
    hold on
    plot(vortex_points(1, :), vortex_points(2, :), 'og')
    plot(-vortex_points(1, :), vortex_points(2, :), 'og')
    

    %% Influence Coefficients (Biot-Savart Law Application)
    vel_right = zeros(N_y, N_y);
    vel_left = zeros(N_y, N_y);
    bound_vortex_right = zeros(N_y, N_y);
    bound_vortex_left = zeros(N_y, N_y);
    
    % Right semi-span aerodynamic influence
    for i = 1:N_y
        for j = 1:N_y
            a = control_points(2, i) - vortex_points(2, j);
            b = control_points(1, i) - vortex_points(1, j);
            c = control_points(2, i) - vortex_points(2, j + 1);
            d = control_points(1, i) - vortex_points(1, j + 1);
            
            e = sqrt(a^2 + b^2);
            f = sqrt(c^2 + d^2);
            g = vortex_points(2, j + 1) - vortex_points(2, j);
            h = vortex_points(1, j + 1) - vortex_points(1, j);
            
            k = ((g * a + h * b) / e) - ((g * c + h * d) / f);
            bound_vortex_right(i, j) = -(1 / b) * (1 + a / e) + (1 / d) * (1 + c / f);
            vel_right(i, j) = (k / (4 * pi * (a * d - c * b))) + (bound_vortex_right(i, j) / (4 * pi));
        end
    end
    
    % Left semi-span aerodynamic influence (mirroring vortex points)
    vortex_points(1, :) = -fliplr(vortex_points(1, :));
    vortex_points(2, :) = fliplr(vortex_points(2, :));
    
    for i = 1:N_y
        for j = 1:N_y
            a = control_points(2, i) - vortex_points(2, j);
            b = control_points(1, i) - vortex_points(1, j);
            c = control_points(2, i) - vortex_points(2, j + 1);
            d = control_points(1, i) - vortex_points(1, j + 1);
            
            e = sqrt(a^2 + b^2);
            f = sqrt(c^2 + d^2);
            g = vortex_points(2, j + 1) - vortex_points(2, j);
            h = vortex_points(1, j + 1) - vortex_points(1, j);
            
            k = ((g * a + h * b) / e) - ((g * c + h * d) / f);
            bound_vortex_left(i, j) = -(1 / b) * (1 + a / e) + (1 / d) * (1 + c / f);
            vel_left(i, j) = (k / (4 * pi * (a * d - c * b))) + (bound_vortex_left(i, j) / (4 * pi));
        end
    end
    
    % Total aerodynamic influence matrices
    influence_matrix = vel_right + flip(vel_left, 2);
    free_vortex_downwash = bound_vortex_right + flip(bound_vortex_left, 2);
    free_vortex_downwash = free_vortex_downwash ./ (4 * pi);
    

    %% System Resolution
    A_matrix = influence_matrix;
    RHS_vector = zeros(N_y, 1);
    
    % Boundary condition formulation (Kinematic flow condition)
    for i = 0:N_y - 1
        RHS_vector(i + 1) = -(alpha + (i + 0.5) * (epsilon / N_y));
    end
    
    % Solve for circulation distribution (Gamma)
    circulation = A_matrix \ RHS_vector;
    

    %% Aerodynamic Characteristics
    % Calculate the mean chord of each panel
    panel_mean_chord = zeros(1, N_y);
    for i = 1:N_y
        panel_mean_chord(i) = (te_nodes(i) + te_nodes(i + 1)) * 0.5 - (le_nodes(i) + le_nodes(i + 1)) * 0.5;
    end
    
    % Quarter-chord coordinates
    x_quarter_chord = zeros(1, N_y);
    vortex_points(2, :) = fliplr(vortex_points(2, :));
    for i = 1:N_y
        x_quarter_chord(i) = (vortex_points(2, i) + vortex_points(2, i + 1)) * 0.5;
    end
    
    % Induced velocity from trailing free vortices
    induced_velocity = zeros(1, N_y);
    for i = 1:N_y
        for j = 1:N_y
            induced_velocity(i) = induced_velocity(i) + (free_vortex_downwash(i, j) * circulation(j));
        end
    end
    
    % Lift Coefficient (Sectional and Wing Total)
    cl_local = zeros(1, N_y);
    for i = 1:N_y
        cl_local(i) = (2 * circulation(i)) / (panel_mean_chord(i) * U_inf);
    end
    CL_wing(v) = (2 / S) * sum(cl_local .* panel_mean_chord .* panel_width, 'all');
    
    % Pitching Moment Coefficient
    cm_y_local = zeros(1, N_y);
    for i = 1:N_y
        cm_y_local(i) = -cl_local(i) * (x_quarter_chord(i) / panel_mean_chord(i));
    end
    CM_y = (2 / (S * mean_aerodynamic_chord)) * sum(cm_y_local .* (panel_mean_chord.^2) .* panel_width, 'all');
    CM_ac = CM_y + CL_wing(v) * (X_ac / mean_aerodynamic_chord);
    
    % Induced Drag Coefficient
    cd_induced_local = zeros(1, N_y);
    for i = 1:N_y
        cd_induced_local(i) = -cl_local(i) * (induced_velocity(i) / U_inf);
    end
    CD_induced = (2 / S) * sum(cd_induced_local .* panel_mean_chord .* panel_width, 'all');
    
end

% Final Wing Lift Coefficient Output
CL_wing = round(CL_wing, 4);