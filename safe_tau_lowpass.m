function fw = safe_tau_lowpass(dgdt, alpha)
% Apply an RC lowpass filter with time constant alpha to dgdt

n     = length(dgdt);
fw    = zeros(n,1);
fw(1) = alpha * dgdt(1);

for i = 2:n
    fw(i) = alpha * dgdt(i) + (1-alpha) * fw(i-1);
end
end