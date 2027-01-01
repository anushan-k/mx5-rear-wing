% Lap time gain with the wing's load put on the right axle.
% A rear wing adds load to the rear tyres and takes some off the front. rear_grip < 1 means the car
% without a wing runs out of rear grip first; 1 is perfectly balanced.
tracks = {'Brands Hatch Indy', 'brands_indy_latlon.csv', 69433; 'Donington Park GP', 'donington_gp_latlon.csv', 67183};
rg = 0.94:0.01:1.02;
out = zeros(numel(rg), 2); old = zeros(1, 2);
for tr = 1:2
    [r, N, L] = racing_line(tracks{tr,2}, tracks{tr,3});
    for i = 1:numel(rg)
        out(i,tr) = lap_time(r, N, L, 0, 7, 0.1, 0, rg(i), false) - lap_time(r, N, L, 0.43, 13, 0.1, 12, rg(i), false);
    end
    old(tr) = lap_time(r, N, L, 0, 7, 0.1, 0, 1, true) - lap_time(r, N, L, 0.43, 13, 0.1, 12, 1, true);
end
fprintf('all four tyres (old method): %.3f %.3f s\n', old);
for i = 1:numel(rg), fprintf('rear_grip %.2f: gain %+.3f %+.3f s\n', rg(i), out(i,:)); end

function t = lap_time(r, N, L, ClA, LD, n, extra_kg, rear_grip, all_four)
    g = 9.81; mu = 1.41; rho = 1.225; Af = 1.8; m = 1110 + extra_kg;
    rpm_pts = [3000 4000 5000 6000 6700 7200]; kw_pts = [56 79 98 116 118 113];
    ratios = [3.709 2.190 1.536 1.177 1.000 0.832]; final = 3.727; radius = 0.313; ds = L/N;
    CdA = 0.40*Af + ClA/LD;
    wb = 2.33; aft = 0.70; h = 1.25; front = 0.48;          % wheelbase, wing behind rear axle, wing height (m)
    Nf0 = front*m*g; Nr0 = (1-front)*m*g;
    D  = @(v) 0.5*rho*ClA*v.^2;  Dr = @(v) D(v)/LD;
    dNr = @(v) D(v)*(1 + aft/wb) + Dr(v)*h/wb;
    dNf = @(v) -D(v)*aft/wb - Dr(v)*h/wb;
    if all_four                                             % check: the old point-mass method
        dNr = @(v) D(v)*(1-front);  dNf = @(v) D(v)*front;
    end
    Ff = @(v) mu*Nf0*(1 + dNf(v)/Nf0).^(1-n);
    Fr = @(v) rear_grip*mu*Nr0*(1 + dNr(v)/Nr0).^(1-n);
    alat = @(v) min(Ff(v)/(front*m), Fr(v)/((1-front)*m));  % both axles must hold their share
    atot = @(v) (Ff(v) + Fr(v))/m;                          % braking, ideal brake balance
    v_corner = sqrt(mu*g*r); bend = isfinite(r);
    for it = 1:400
        v_corner(bend) = min(sqrt(alat(v_corner(bend)).*r(bend)), 120);
    end
    [~, k] = min(v_corner);
    v_limit = circshift(v_corner, 1-k); v_limit(end+1) = v_limit(1);
    r_lap = circshift(r, 1-k); r_lap(end+1) = r_lap(1);
    v = zeros(N+1,1); v(1) = v_limit(1);
    for i = 1:N
        rpm = (v(i)/(2*pi*radius))*60*final*ratios;
        kw  = interp1(rpm_pts, kw_pts, rpm);
        F_engine = 0.85*max(kw)*1000/v(i);
        share = sqrt(max(1 - (v(i)^2/r_lap(i)/alat(v(i)))^2, 0));
        a = (min(F_engine, Fr(v(i))*share) - 0.5*rho*CdA*v(i)^2)/m;
        v(i+1) = min(sqrt(v(i)^2 + 2*a*ds), v_limit(i+1));
    end
    vb = zeros(N+1,1); vb(end) = v_limit(end);
    for i = N:-1:1
        used = min(vb(i+1)^2/r_lap(i+1)/alat(vb(i+1)), 1);
        a_left = atot(vb(i+1))*sqrt(1 - used^2);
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