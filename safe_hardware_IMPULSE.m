function hw = safe_hardware_IMPULSE()

hw.name          = 'MP_GradSys_K2298_2250V_1250A_IX_IMPULSE';
hw.model         = 'Peripheral';
hw.checksum      = '3135121992';
hw.dependency    = '';

hw.x.tau1        =  0.3380;    % ms
hw.x.tau2        =  10.0;      % ms
hw.x.tau3        =  0.7580;    % ms
hw.x.a1          =  0.1000;
hw.x.a2          =  0.1000;
hw.x.a3          =  0.8000;
hw.x.stim_limit  =  155.2724;  % T/m/s
hw.x.stim_thresh =  124.2180;  % T/m/s
hw.x.g_scale     =  0.4985;    % 1

hw.y.tau1        =  1.0;       % ms
hw.y.tau2        =  28.4000;   % ms
hw.y.tau3        =  0.1750;    % ms
hw.y.a1          =  0.3452;
hw.y.a2          =  0.5000;
hw.y.a3          =  0.1548;
hw.y.stim_limit  =  136.9000;  % T/m/s
hw.y.stim_thresh =  109.5200;  % T/m/s
hw.y.g_scale     =  0.4623;    % 1

hw.z.tau1        =  0.2990;    % ms
hw.z.tau2        =  30.0;      % ms
hw.z.tau3        =  1.0;       % ms
hw.z.a1          =  0.1624;
hw.z.a2          =  0.5000;
hw.z.a3          =  0.3376;
hw.z.stim_limit  =  65.1033;   % T/m/s
hw.z.stim_thresh =  52.0830;   % T/m/s
hw.z.g_scale     =  0.2805;    % 1