function Param_setGlobalConstant
%%-----------------------------------------------------
% Set global constants for the FDTD simulation
%
% Globals defined:
%   v      - Speed of sound (m/s)
%   rho    - Medium density (kg/m^3)
%   beta   - Nonlinearity parameter
%   delta  - dissipation coefficient
%   fc     - Source center frequency (Hz)
%   p0     - Source amplitude
%%-----------------------------------------------------

    global v rho beta delta fc p0

    % Physical constants
    v     = 343;        % Speed of sound in air (m/s)
    rho   = 1.21;       % Density of air (kg/m^3)
    beta  = 1.2;        % Nonlinear parameter
    delta = 2e-5;       % Dissipation coefficient
    fc    = 40e3;       % Source center frequency (Hz)
    p0    = 1;          % Source amplitude

    % Note: lambda can be computed as lambda = v/fc if needed
end