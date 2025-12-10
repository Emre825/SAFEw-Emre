function hw = safe_hardware_CimaX()

hw.name          = 'MP_GradSys_P034_X60';
hw.model         = 'Peripheral';
hw.checksum      = '179577706';
hw.dependency    = '';

hw.x.tau1        =  0.6;      % ms
hw.x.tau2        =  12.0;     % ms
hw.x.tau3        =  0.2;      % ms
hw.x.a1          =  0.412;
hw.x.a2          =  0.2;
hw.x.a3          =  0.388;
hw.x.stim_limit  =  37.077;   % T/m/s
hw.x.stim_thresh =  29.661;   % T/m/s
hw.x.g_scale     =  0.3324;   % 1

hw.y.tau1        =  0.889;    % ms
hw.y.tau2        =  12.0;     % ms
hw.y.tau3        =  0.193;    % ms
hw.y.a1          =  0.439;
hw.y.a2          =  0.3;
hw.y.a3          =  0.261;
hw.y.stim_limit  =  22.988;   % T/m/s
hw.y.stim_thresh =  18.391;   % T/m/s
hw.y.g_scale     =  0.3369;   % 1

hw.z.tau1        =  0.839;    % ms
hw.z.tau2        =  12.0;     % ms
hw.z.tau3        =  0.2;      % ms
hw.z.a1          =  0.3;
hw.z.a2          =  0.273;
hw.z.a3          =  0.427;
hw.z.stim_limit  =  32.209;   % T/m/s
hw.z.stim_thresh =  25.768;   % T/m/s
hw.z.g_scale     =  0.3059;   % 1