function [p_out] = FW_FD(N, NPml, Nt, Ds, Dt, S, Locs_t, t_s, Locs_f)
%%-----------------------------------------------------
% Finite-Difference Time-Domain (FDTD) Solver
%
% Inputs:
%   N       - Size of simulation domain [Nx, Ny, Nz]
%   NPml    - Thickness of PML absorbing layer
%   Nt      - Number of time steps
%   Ds      - Spatial discretization size
%   Dt      - Time step size
%   S       - Source signal
%   Locs_t  - Array element coordinates
%   t_s     - Time delays for focal point
%   Locs_f  - Focal point coordinates (determine the cut-off for data output)
%
% Output:
%   p_out   - Pressure field at focal plane over time
%%-----------------------------------------------------
global v rho beta delta fc lambda p0

%% --- Initialize variables ---
Ntd = 6;                          % Number of previous time steps to store
p   = zeros([N, Ntd]);            % Pressure field tensor
[damping] = PML_mask(N, NPml, Dt); % Compute PML damping mask

figure
imagesc(squeeze(damping(:, Locs_f(2), :)))
colorbar
title('PML Damping Slice at Focus Y')

% Temporal derivative coefficients
coe_td1 = [1; -1] / Dt;                       % 1st-order derivative
coe_td3 = [6; -23; 34; -24; 8; -1] / (2*Dt^3); % 3rd-order derivative

% Coefficients for LHS and RHS of Westervelt function
Coe_LHS1 = (2*beta) / (rho * v^4 * Dt^2);
Coe_LHS2 = -1 / (rho * v^2 * Dt^2);
Coe_d1   = 2*beta / (rho * v^4);
Coe_d3   = delta / v^4;

Nd = length(N);                     % Number of spatial dimensions
idx = repmat({':'}, 1, Nd+1);       % Indexing template for p
idx{end} = 1;

idx_sp = repmat({':'}, 1, Nd);       % Indexing template for spatial derivatives
idx_m = repmat({':'}, 1, Nd+1);     
idx_m{end} = 1;
idx_m{1}   = Locs_f(1);             % Focus plane slice (output at y-z plane)

p_out = zeros(N(2), N(3), Nt);      % Initialize the output pressure at focal plane
idx_s  = cell(1, Nd);               % Initialize for source indexing 

%% --- Time stepping loop ---
for nt = 1:Nt
    pc = p(idx{:});                  % Current pressure slice p^n

    % Temporal derivatives
    idx{end} = 1:2;
    p_td1 = tensorprod(p(idx{:}), coe_td1, Nd+1, 1); % 1st-order derivative
    p_td3 = tensorprod(p, coe_td3, Nd+1, 1);         % 3rd-order derivative

    % Spatial derivatives
    p_sd = zeros(size(pc));
    for ii = 1:Nd
        p_sd = p_sd + FD_spatial2(pc, ii, Ds(ii), idx_sp);
    end

    % Compute RHS and LHS
    RHS     = -p_sd - Coe_d1 * p_td1.^2 - Coe_d3 * p_td3;
    coe_LHS = Coe_LHS1 * pc + Coe_LHS2;

    % Update pressure at next time step
    idx{end} = 2;               %p^{n-1}
    pn = RHS ./ coe_LHS + 2*pc - p(idx{:});

    % Apply PML damping
    pn = damping .* pn;               

    % Shift pressure history tensor
    p = circshift(p, 1, Nd+1);
    idx{end} = 1;
    p(idx{:}) = pn;

    %% --- Add sources ---
    for ii = 1:size(Locs_t, 2)
        for jj = 1:Nd
            idx_s{jj} = Locs_t(jj, ii);
        end
        idx_s{Nd+1} = 1;
        p(idx_s{:}) = p(idx_s{:}) + S(nt + t_s(ii));
    end

    %% --- Store or visualize ---
    if 0 == 1  % Debug plotting (disabled)
        if nt == 1
            figure
        end
        imagesc(squeeze(p(idx_m{:})))
        title(['nt=', num2str(nt)])
        colorbar
        drawnow
    else
        p_out(:, :, nt) = squeeze(p(idx_m{:})); % Save focal plane
    end
end
end

%% --- Spatial derivative helper function ---
function [p_sdN] = FD_spatial2(pc, dim, Ds, idx_sp)
% 4th-order finite difference for second derivative in given dimension
    coe_d = [-1, 16, -30, 16, -1]; 
    No    = length(coe_d);
    NN    = size(pc, dim);
    p_sdN = zeros(size(pc));
    
    idx_l = idx_sp;
    idx_l{dim} = 3:NN-2;  % Target indices
    idx_r = idx_sp;
    
    for ii = 1:No
        idx_r{dim} = ii:NN-5+ii;
        p_sdN(idx_l{:}) = p_sdN(idx_l{:}) + coe_d(ii) * pc(idx_r{:});
    end
    
    p_sdN = p_sdN / (12 * Ds^2);
end

%% --- PML damping mask function ---
function [damping] = PML_mask(N, NPml, Dt)
    m = 5;                 % Polynomial order for PML profile
    sigma_max = 2 / Dt;    % Maximum damping

    % Initialize damping array
    damping = zeros(N);

    % X-direction PML
    sigma_x = zeros(N(1), 1);
    for i = 1:NPml
        x = (NPml-i+1)/NPml;
        sigma_x(i) = sigma_max * x^m;
        sigma_x(N(1)-i+1) = sigma_max * x^m;
    end

    % Y-direction PML
    sigma_y = zeros(N(2),1);
    for j = 1:NPml
        x = (NPml-j+1)/NPml;
        sigma_y(j) = sigma_max * x^m;
        sigma_y(N(2)-j+1) = sigma_max * x^m;
    end

    % Z-direction PML (3D only)
    if length(N) == 3
        sigma_z = zeros(N(3),1);
        for k = 1:NPml
            x = (NPml-k+1)/NPml;
            sigma_z(k) = sigma_max * x^m;
            sigma_z(N(3)-k+1) = sigma_max * x^m;
        end
    end

    % Build full damping array
    if length(N) == 2
        for i = 1:N(1)
            for j = 1:N(2)
                sigma = sigma_x(i) + sigma_y(j);
                damping(i,j) = 1/(1 + Dt*sigma);
            end
        end
    elseif length(N) == 3
        for i = 1:N(1)
            for j = 1:N(2)
                for k = 1:N(3)
                    sigma = sigma_x(i) + sigma_y(j) + sigma_z(k);
                    damping(i,j,k) = 1/(1 + Dt*sigma);
                end
            end
        end
    end
end