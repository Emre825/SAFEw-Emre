function [comp, out] = safe_pns_components(gwf, dt, hw)
% gwf: [N x 3] gradient (T/m), dt: s, hw: SAFE hw struct (with .x,.y,.z)
% comp: per-axis per-filter contributions (already scaled to %)
% out : per-axis PNS % and total norm %

    % --- derivative (slew) ---
    dgdt = [diff(gwf)/dt; zeros(1,3)];   % pad to length N

    % inner util: run three filters for one axis struct
    function C = filt_axis(d, hwa)
        % time-constant alphas (tau in ms in hw)
        a1 = dt / (hwa.tau1*1e-3 + dt);
        a2 = dt / (hwa.tau2*1e-3 + dt);
        a3 = dt / (hwa.tau3*1e-3 + dt);

        f1 = safe_tau_lowpass(    d , a1);  s1 = hwa.a1 * abs(f1);
        f2 = safe_tau_lowpass(abs(d), a2);  s2 = hwa.a2 *      f2 ;
        f3 = safe_tau_lowpass(    d , a3);  s3 = hwa.a3 * abs(f3);

        % scale to percent exactly as in safe_pns_model
        scale = (hwa.g_scale / hwa.stim_limit) * 100;
        C.s1 = s1 * scale;  % τ1 path (rectifier position as in model)
        C.s2 = s2 * scale;  % τ2 path
        C.s3 = s3 * scale;  % τ3 path
        C.sum = C.s1 + C.s2 + C.s3;
    end

    % run per axis (only compute for axes present in gwf)
    comp = struct();
    if size(gwf,2) >= 1
        comp.x = filt_axis(dgdt(:,1), hw.x);
    end
    if size(gwf,2) >= 2
        comp.y = filt_axis(dgdt(:,2), hw.y);
    end
    if size(gwf,2) >= 3 && isfield(hw,'z')
        comp.z = filt_axis(dgdt(:,3), hw.z);
    end


    % final outputs (same as safe_plot expects)
    % fill missing axes with zeros so sizes align
    N = size(gwf,1);
    get = @(f,ax) (isfield(comp,ax) * comp.(ax).sum) + (~isfield(comp,ax))*zeros(N,1);
    out.pns_xyz = [get('sum','x'), get('sum','y'), get('sum','z')];
    out.pns_norm = sqrt(sum(out.pns_xyz.^2,2));  % dashed "nrm" in SAFE plots
end