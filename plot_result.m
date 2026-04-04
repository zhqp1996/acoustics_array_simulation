%% Clear environment
clear
clc
close all

%% Paths
currentFolder = fileparts(mfilename('fullpath'));
folder_result = fullfile(currentFolder,'result');

%% Plot parameters
Ds = 0.7e-3;      % Spatial grid size (m)
zf = 150;         % Focus location index (z)
yf = 105;         % Focus location index (y)
nt = 429;         % Time step to visualize

%% Result files
files = { ...
    'FD_p_PML_3D_tr_A5.mat', ...
    'FD_p_PML_3D_tr_B5.mat', ...
    'FD_p_PML_3D_tr_AB5.mat'};

titles = { ...
    'Array A', ...
    'Array B', ...
    'Combined field'};

%% Loop through result files
for k = 1:length(files)

    % Load simulation result
    data = load(fullfile(folder_result,files{k}));
    field = cell2mat(struct2cell(data));

    % Generate coordinate axes
    z = (1:size(field,1)) * Ds;
    y = (1:size(field,2)) * Ds;

    % Plot pressure field
    figure
    imagesc(y, z, field(:,:,nt))
    hold on

    % Mark focal point
    scatter(zf*Ds, yf*Ds, 80, 'r', 'filled')

    % Formatting
    colorbar
    xlim([100 200] * Ds)
    ylim([60 160] * Ds)

    xlabel('z (m)')
    ylabel('y (m)')
    title(titles{k})

    % Adjust axis position to remove extra whitespace
    set(gca,'Position', ...
        get(gca,'OuterPosition') - ...
        get(gca,'TightInset') * ...
        [-1.1 -0.2 1.1 0.3; 0 -1 0 1; 0 0 1 0; 0 0 0 1]);

end