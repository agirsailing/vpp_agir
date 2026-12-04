function env = get_env_params()
% GET_ENV_PARAMS  Physical constants and the properties of water and air.
%
% Change these for another sailing venue (fresh/salt water, temperature, altitude).

    %% Constants
    env.g = 9.81;                           % [m/s^2]
    env.kn2ms = 0.514444;                   % [m/s per kn]
    env.ms2kn = 1/env.kn2ms;                % [kn per m/s]

    %% Water (fresh, 22 degC, Lake Garda)
    env.water.rho = 997.8;                  % [kg/m^3] density (sea water: ~1025)
    env.water.nu  = 0.955e-6;               % [m^2/s] kinematic viscosity

    %% Air (25 degC, 65 m elevation -> 100.55 kPa)
    env.air.rho = 1.175;                    % [kg/m^3] density
    env.air.nu  = 1.56e-5;                  % [m^2/s] kinematic viscosity
end