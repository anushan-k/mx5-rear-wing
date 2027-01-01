% Stage 1: what downforce and drag should the wing aim for?
% Built from your lap_v5.m (your originals are unchanged). Two additions:
%   1. a wing: downforce 0.5*rho*ClA*v^2, drag ClA/LD added to the car's
%   2. tyre load sensitivity: grip grows more slowly than the load on the tyre
%         grip = mu * N0 * (N/N0)^(1-n),  N0 = load with no wing
%      n = 0 is the old behaviour. n = 0.1 is an ASSUMED typical value.
tracks = {'Brands Hatch Indy', 'brands_indy_latlon.csv', 69433; ...
          'Donington Park GP', 'donington_gp_latlon.csv', 67183};
ClAs = 0:0.2:0.8;  LDs = [4 7 10];  ns = [0 0.1 0.2];
results = [];
for tr = 1:2
    [r, N, L] = racing_line(tracks{tr,2}, tracks{tr,3});
    for n = ns
        for LD = LDs
            for ClA = ClAs
                t = lap_time(r, N, L, ClA, LD, n, 5*(ClA>0));
                results(end+1,:) = [tr n LD ClA t]; %#ok<SAGROW>
            end
        end
    end
end
T = array2table(results, 'VariableNames', {'track','n','LiftDrag','ClA','lap_s'});
writetable(T, 'stage1_results.csv');

pick = @(tr,n,LD,ClA) T.lap_s(T.track==tr & T.n==n & T.LiftDrag==LD & abs(T.ClA-ClA)<1e-9);
for tr = 1:2
    fprintf('\n%s: no wing %.2f s\n', tracks{tr,1}, pick(tr,0.1,7,0));
    fprintf('Gain in seconds with n = 0.1 (rows ClA, columns L/D 4, 7, 10)\n');
    for ClA = ClAs(2:end)
        fprintf('  ClA %.1f: %6.2f %6.2f %6.2f\n', ClA, pick(tr,0.1,4,0)-pick(tr,0.1,4,ClA), ...
            pick(tr,0.1,7,0)-pick(tr,0.1,7,ClA), pick(tr,0.1,10,0)-pick(tr,0.1,10,ClA));
    end
    fprintf('Tyre assumption, ClA 0.4 and L/D 7: gain %.2f (n=0), %.2f (n=0.1), %.2f (n=0.2)\n', ...
        pick(tr,0,7,0)-pick(tr,0,7,0.4), pick(tr,0.1,7,0)-pick(tr,0.1,7,0.4), pick(tr,0.2,7,0)-pick(tr,0.2,7,0.4));
end

figure('Position',[100 100 900 380]);
for tr = 1:2
    subplot(1,2,tr); hold on; grid on
    for LD = LDs
        g = arrayfun(@(c) pick(tr,0.1,LD,0) - pick(tr,0.1,LD,c), ClAs);
        plot(ClAs, g, '.-', 'LineWidth', 1.5, 'MarkerSize', 14)
    end
    title(tracks{tr,1}); xlabel('Wing downforce area, ClA (m^2)'); ylabel('Time gained per lap (s)')
    legend('L/D 4', 'L/D 7', 'L/D 10', 'Location', 'northwest')
end
exportgraphics(gcf, 'stage1_targets.png', 'Resolution', 150)

function t = lap_time(r, N, L, ClA, LD, n, extra_kg)
    g = 9.81; mu = 1.41; rho = 1.225; Af = 1.8; m = 1110 + extra_kg;
    rpm_pts = [3000 4000 5000 6000 6700 7200]; kw_pts = [56 79 98 116 118 113];
    ratios = [3.709 2.190 1.536 1.177 1.000 0.832]; final = 3.727; radius = 0.313; ds = L/N;
    CdA = 0.40*Af + ClA/LD;
    D = @(v) 0.5*rho*ClA*v.^2;
    amax = @(v) mu*g*(1 + D(v)/(m*g)).^(1-n);              % grip in m/s^2
    v_corner = sqrt(mu*g*r); bend = isfinite(r);
    for it = 1:400                                          % speed and downforce depend on each other
        v_corner(bend) = min(sqrt(amax(v_corner(bend)).*r(bend)), 120);
    end
    [~, k] = min(v_corner);
    v_limit = circshift(v_corner, 1-k); v_limit(end+1) = v_limit(1);
    r_lap = circshift(r, 1-k); r_lap(end+1) = r_lap(1);
    v = zeros(N+1,1); v(1) = v_limit(1);
    for i = 1:N
        rpm = (v(i)/(2*pi*radius))*60*final*ratios;
        kw  = interp1(rpm_pts, kw_pts, rpm);
        F_engine = 0.85*max(kw)*1000/v(i);
        share = sqrt(max(amax(v(i))^2 - (v(i)^2/r_lap(i))^2, 0))/amax(v(i));
        Nr = 0.52*m*g;
        F_traction = mu*Nr*(1 + D(v(i))/Nr)^(1-n);          % rear wing loads the rear tyres
        a = (min(F_engine, F_traction*share) - 0.5*rho*CdA*v(i)^2)/m;
        v(i+1) = min(sqrt(v(i)^2 + 2*a*ds), v_limit(i+1));
    end
    vb = zeros(N+1,1); vb(end) = v_limit(end);
    for i = N:-1:1
        a_left = sqrt(max(amax(vb(i+1))^2 - (vb(i+1)^2/r_lap(i+1))^2, 0));
        vb(i) = min(sqrt(vb(i+1)^2 + 2*(a_left + 0.5*rho*CdA*vb(i+1)^2/m)*ds), v_limit(i));
    end
    vf = min(v, vb);
    t = sum(ds ./ vf(1:end-1));
end

function [r, N, L] = racing_line(file, xscale)
T = readmatrix(file);
lat = T(:,1);
lon = T(:,2);
x = (lon - lon(1))*xscale;
y = (lat - lat(1))*111195;


g = 9.81;
mu = 1.41;

r = inf(size(x));

for i = 2:length(x)-1
    a = sqrt((x(i)-x(i-1))^2 + (y(i)-y(i-1))^2);
    b = sqrt((x(i+1)-x(i))^2 + (y(i+1)-y(i))^2);
    c = sqrt((x(i+1)-x(i-1))^2 + (y(i+1)-y(i-1))^2);
    A = 0.5*abs((x(i)-x(i-1))*(y(i+1)-y(i-1)) - (x(i+1)-x(i-1))*(y(i)-y(i-1)));
    r(i) = (a*b*c)/(4*A);

end

v_corner = sqrt(mu*g*r);

x(end+1) = x(1);          
y(end+1) = y(1);

d = sqrt(diff(x).^2 + diff(y).^2);
dist = [0; cumsum(d)];

L = dist(end);
N = round(L/5);
snew = (0:N-1)' * L/N;

xn = interp1(dist, x, snew, 'spline');
yn = interp1(dist, y, snew, 'spline');

w = 20;
xp = smoothdata([xn(end-w+1:end); xn; xn(1:w)], 'gaussian', 9);
yp = smoothdata([yn(end-w+1:end); yn; yn(1:w)], 'gaussian', 9);
xn = xp(w+1:end-w);
yn = yp(w+1:end-w);

x = xn;
y = yn;

tx = circshift(x,-1) - circshift(x,1);
ty = circshift(y,-1) - circshift(y,1);
len = sqrt(tx.^2 + ty.^2);
nx = -ty./len;
ny =  tx./len;

off = zeros(size(x));
best = pathscore(x, y);
dots = (1:N)';

for width = [16 8 4]
    for pass = 1:100
        before = best;
        for centre = 1:4:N
            away = mod(dots - centre + N/2, N) - N/2;
            hump = exp(-away.^2/(2*width^2));
            for step = [0.5 -0.5 0.1 -0.1]
                trial = off + step*hump;
                trial = max(min(trial, 4.15), -4.15);
                new = pathscore(x + trial.*nx, y + trial.*ny);
                if new < best
                    best = new;
                    off = trial;
                    break
                end
            end
        end
        if before - best < 1e-6, break, end
    end
end


x = x + off.*nx;
y = y + off.*ny;
L = sum(sqrt(diff([x; x(1)]).^2 + diff([y; y(1)]).^2));

r = inf(size(x));

for i = 2:length(x)-1
    a = sqrt((x(i)-x(i-1))^2 + (y(i)-y(i-1))^2);
    b = sqrt((x(i+1)-x(i))^2 + (y(i+1)-y(i))^2);
    c = sqrt((x(i+1)-x(i-1))^2 + (y(i+1)-y(i-1))^2);
    A = 0.5*abs((x(i)-x(i-1))*(y(i+1)-y(i-1)) - (x(i+1)-x(i-1))*(y(i)-y(i-1)));
    r(i) = (a*b*c)/(4*A);

end

N = numel(x);
end

function s = pathscore(x, y)
xa = circshift(x,1);    ya = circshift(y,1);
xb = circshift(x,-1);   yb = circshift(y,-1);
a = sqrt((x-xa).^2 + (y-ya).^2);
b = sqrt((xb-x).^2 + (yb-y).^2);
c = sqrt((xb-xa).^2 + (yb-ya).^2);
A = 0.5*abs((x-xa).*(yb-ya) - (xb-xa).*(y-ya));
s = sum((4*A./(a.*b.*c)).^2);
end