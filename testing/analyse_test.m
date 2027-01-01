% Compare a bench test of one upright with the predictions. See report/test_plan.pdf.
% Inputs (in this folder):  loads.csv   columns: load_N, deflection_mm
%                           tap.csv     columns: time_s, accel  (sideways, after a light tap)
% Both files must hold real readings. The script stops if either is missing.
here = fileparts(mfilename('fullpath'));

specimen = 'printed';                        % 'printed' (half size PLA) or 'full' (aluminium)
E_al = 70e3;  E_pla = 3500;                  % MPa. Replace E_pla with the value from your coupon test
rho_al = 2700; rho_pla = 1240;               % kg/m^3
fea_mm_per_100N = 1.01;  fea_hz = 33.6;      % full size aluminium, brace point held
if strcmp(specimen, 'printed')
    s = 0.5;
    pred_per_N = fea_mm_per_100N/100 * (E_al/E_pla) / s;
    pred_hz = fea_hz * sqrt((E_pla/rho_pla)/(E_al/rho_al)) / s;
else
    pred_per_N = fea_mm_per_100N/100;  pred_hz = fea_hz;
end

for name = ["loads.csv", "tap.csv"]
    assert(isfile(fullfile(here,name)), 'Missing %s. Put your own test readings in this folder.', name);
end
T = readmatrix(fullfile(here,'loads.csv'));  load_N = T(:,1);  defl = T(:,2);
T = readmatrix(fullfile(here,'tap.csv'));    t = T(:,1);       acc = T(:,2);

% stiffness: straight line through loading and unloading
p = polyfit(load_N, defl, 1);
residual = defl(end) - defl(1);
% first frequency: peak of the spectrum, refined with a parabola through three points
fs = 1/mean(diff(t));  n = 2^nextpow2(8*numel(acc));
w = 0.5 - 0.5*cos(2*pi*(0:numel(acc)-1)'/(numel(acc)-1));
A = abs(fft((acc - mean(acc)).*w, n));  A = A(1:n/2);  f = (0:n/2-1)'*fs/n;
A(f < 3) = 0;  [~, k] = max(A);
d = 0.5*(A(k-1) - A(k+1)) / (A(k-1) - 2*A(k) + A(k+1));
f1 = f(k) + d*fs/n;

fprintf('Deflection: %.4f mm/N measured, %.4f predicted (%+.0f%%)\n', p(1), pred_per_N, 100*(p(1)/pred_per_N - 1));
fprintf('Left over after unloading: %.3f mm (limit 0.05)\n', residual);
fprintf('First frequency: %.1f Hz measured, %.1f predicted (%+.0f%%)\n', f1, pred_hz, 100*(f1/pred_hz - 1));
result = ["FAIL","PASS"];
fprintf('Deflection within 30%% of prediction: %s\n', result(1 + (abs(p(1)/pred_per_N - 1) <= 0.30)));
fprintf('No permanent set: %s\n', result(1 + (abs(residual) <= 0.05)));
fprintf('Frequency within 20%% of prediction: %s\n', result(1 + (abs(f1/pred_hz - 1) <= 0.20)));
