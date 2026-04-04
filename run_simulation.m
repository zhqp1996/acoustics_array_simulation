%% Clear workspace and command window
clear
clc
close all

%% === Global Parameters ===
Param_setGlobalConstant
global v rho beta delta fc p0

%% === Simulation Parameters ===
FWHM  = 15e3;                     % Pulse full-width half-maximum (Hz)
Ne    = 11;                       % Number of elements per array dimension
N_doi = [150,150,240];            % Domain size (without PML)
Nd    = length(N_doi);            % Spatial dimensions
Ds    = 0.7e-3 * ones(1,Nd);      % Mesh size (< 1/10 wavelengths)
cf    = 0.5;                      % curant factor
Dt    = 1/v/sqrt(sum(1./Ds.^2)) * cf;  % Time step
d     = 3.5e-3 / Ds(1);           % Element spacing (< lambda/2)

NPml  = 30;                       % PML thickness
N     = N_doi + 2*NPml;           % Total grid size including PML
Nt    = 1000;                     % Number of time steps

%% === Array A: Generate Element Positions ===
xA = ceil(d * ([0:Ne-1] - (Ne-1)/2) + N(1)/2);  % X coordinates
yA = ceil(d * ([0:Ne-1] - (Ne-1)/2) + N(2)/2);  % Y coordinates
[XA_grid, YA_grid] = meshgrid(xA, yA);


XA = XA_grid(:).';
YA = YA_grid(:).';
ZA = 50 + NPml * ones(1, length(XA));            % Fixed Z plane
Locs_arrayA = [XA; YA; ZA];                      % Array A coordinate matrix

%% === Array B: Generate Element Positions ===
xB = ceil(d * ([0:Ne-1] - (Ne-1)/2) + N(1)/2);
yB = ceil(d * ([0:Ne-1] - (Ne-1)/2) + N(2)/2);
[XB_grid, YB_grid] = meshgrid(xB, yB);


XB = XB_grid(:).';
YB = YB_grid(:).';
ZB = (N(3) - NPml - 50) * ones(1, length(XB));
Locs_arrayB = [XB; YB; ZB];                       % Array B coordinate matrix

%% === Focus Point Settings ===
x_f  = ceil(N(1)/2);
y_f  = ceil(N(2)/2);
z_f  = (mean(ZB) + mean(ZA)) / 2;
Locs_f = [x_f; y_f; z_f];                        % Focal point coordinates
t_max = max(round(vecnorm((Locs_f - [Locs_arrayA, Locs_arrayB]).*Ds.') / v / Dt));

%% === Main Loop: Array A, B, and A+B ===
for flag_a = 1:3
    switch flag_a
        case 1
            Locs_array = Locs_arrayA;
            pout = 'tr_A5';
        case 2
            Locs_array = Locs_arrayB;
            pout = 'tr_B5';
        otherwise
            Locs_array = [Locs_arrayA, Locs_arrayB];
            pout = 'tr_AB5';
    end

    % Generate source signal for the array
    [X, t_f] = source_array_Gp(fc, FWHM, Nt, Dt, Ds, Locs_array, Locs_f, t_max);

    % Compute the pressure field using FDTD
    p_out = FW_FD(N, NPml, Nt, Ds, Dt, X, Locs_array, t_f, Locs_f);

    % Save the simulation results
    currentFolder = fileparts(mfilename('fullpath'));
    folder_result = fullfile(currentFolder, 'result');
    if ~exist(folder_result, 'dir')
    mkdir(folder_result);
    end
    doc_name = ['FD_p_PML_3D_', pout, '.mat'];
    save(fullfile(folder_result, doc_name), 'p_out');
end

%% === Source Signal Generation Function ===
function [X, t_f] = source_array_Gp(fc, FWHM, Nt, Dt, Ds, Locs_array, Locs_f, t_max)
    global p0 v

    % Calculate time delays from each element to focus point
    diffs = (Locs_array - Locs_f).*Ds.';  % 3×N matrix of weighted differences
    t_ij = round(sqrt(sum(diffs.^2,1)) / v / Dt);  % 1×N vector of time steps

    % Adjust start times based on maximum delay
    t_d  = max(t_ij) - t_ij;
    nt0  = max(t_max- t_ij) + 1;   % X(nt0):=X(0)
    t_f  = nt0 - t_d;

    % Time vector for signal generation
    t = [0:1.5*Nt-1] * Dt;

    % Gaussian envelope parameters
    sigma = 2 * sqrt(2 * log(2)) / (2 * pi * FWHM);
    t0    = nt0 * Dt;

    % Generate modulated Gaussian pulse
    X = p0 * exp(-(t - 4*sigma - t0).^2 / (2*sigma^2)) ...
        .* sin(2*pi*fc*(t - 4*sigma - t0));

    % Apply time window to avoid non-zero initial values
    W = zeros(size(X));
    W(round(t0/Dt) : round((8*sigma + t0)/Dt)) = 1;
    X = X .* W;
end