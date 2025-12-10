function hw = safe_hardware_W60SC72()

hw.name          = 'MP_GradSys_K2298_SC72CD_BASE';
hw.model         = 'Peripheral';
hw.checksum      = '2004506428';
hw.dependency    = '';

hw.x.tau1        =  0.1635;    % ms
hw.x.tau2        =  12.0;      % ms
hw.x.tau3        =  0.5955;    % ms
hw.x.a1          =  0.267;
hw.x.a2          =  0.226;
hw.x.a3          =  0.507;
hw.x.stim_limit  =  33.3421;   % T/m/s
hw.x.stim_thresh =  26.67368;  % T/m/s
hw.x.g_scale     =  0.3176;    % 1

hw.y.tau1        =  0.1595;    % ms
hw.y.tau2        =  12.0;      % ms
hw.y.tau3        =  0.590;     % ms
hw.y.a1          =  0.281;
hw.y.a2          =  0.206;
hw.y.a3          =  0.513;
hw.y.stim_limit  =  32.0231;   % T/m/s
hw.y.stim_thresh =  25.61848;  % T/m/s
hw.y.g_scale     =  0.3216;    % 1

hw.z.tau1        =  0.159;     % ms
hw.z.tau2        =  12.0;      % ms
hw.z.tau3        =  0.585;     % ms
hw.z.a1          =  0.282;
hw.z.a2          =  0.207;
hw.z.a3          =  0.511;
hw.z.stim_limit  =  28.8430;   % T/m/s
hw.z.stim_thresh =  23.0744;   % T/m/s
hw.z.g_scale     =  0.2676;    % 1