% Photoacoustic signal from 
% a) Infinite slab
% b) Finite sphere
% Use SI units
clear all

% Shared constants
v_s    = 1500;        % speed of sound (m/s)
p_0    = 1;           % initial pressure
sigma  = 1e-7;        % Std of pulse (s)
num_t  = 500;         % Number of time steps
num_plots = 4;
source_width = 1E-3;     % Shared source length
common_axis_scale = 3;

% Slab constants
d      = source_width;        % slab thickness (m)
z_max  = common_axis_scale*d;
z      = linspace(-z_max, z_max, 2000);

% Sphere constants
R_s    = source_width;        % Sphere radius (m)
r_max  = common_axis_scale*R_s;
r      = linspace(1e-5, r_max, 2000);

% Simulation time duration
t_delta = linspace(-1*sigma, source_width*common_axis_scale/v_s+5*sigma, num_t);
dt_delta = (source_width*common_axis_scale+6*sigma)/(num_t-1);
t_gauss = linspace(-10*sigma, source_width*common_axis_scale/v_s+5*sigma, num_t);
dt_gauss = (source_width*common_axis_scale+15*sigma)/(num_t-1);
source = exp(-t_gauss'.^2/2/sigma^2)/sqrt(2*pi)/sigma;

% Slab
[z_delta_slab, t_delta_slab] = meshgrid(z, t_delta);
p_delta_slab = p_slab(p_0,v_s,d,z_delta_slab,t_delta_slab);
[z_gauss_slab, t_gauss_slab] = meshgrid(z, t_gauss);
p_gauss_slab = conv2(p_slab(p_0,v_s,d,z_gauss_slab,t_gauss_slab), source*dt_gauss, 'same');

% Sphere
[r_delta_sphere, t_delta_sphere] = meshgrid(r, t_delta);
p_delta_sphere = p_sphere(p_0,v_s,R_s,r_delta_sphere,t_delta_sphere);
[r_gauss_sphere, t_gauss_sphere] = meshgrid(r, t_gauss);
p_gauss_sphere = conv2(p_sphere(p_0,v_s,R_s,r_gauss_sphere,t_gauss_sphere), source*dt_gauss, 'same');

% Plot delta responses
figure;
colororder(parula(num_t/50))
ax_delta_slab = axes();
hold on
figure;
colororder(parula(num_t/50))
ax_delta_sphere = axes();
hold on

for i = 1:50:num_t
    plot(ax_delta_slab, z_delta_slab(i,:), p_delta_slab(i,:));
    plot(ax_delta_sphere, r_delta_sphere(i,:), p_delta_sphere(i,:));
    hold off
end
hold(ax_delta_slab, 'off')

% Plot Gaussian responses
figure;
colororder(parula(num_t/50))
ax_gauss_slab = axes();
hold on
figure;
colororder(parula(num_t/50))
ax_gauss_sphere = axes();
hold on

for i = 1:50:num_t
    plot(ax_gauss_slab, z_gauss_slab(i,:), p_gauss_slab(i,:));
    plot(ax_gauss_sphere, r_gauss_sphere(i,:), p_gauss_sphere(i,:));
    hold off
end
hold(ax_gauss_slab, 'off')

function out = p_slab(p_0,v_s,d,z,t)
out = p_0/2*(rect((z + v_s*t)/d)+ ...
    rect((z - v_s*t)/d)).*u(t);
end

function out = p_sphere(p_0,v_s,R_s,r,t)
out = p_0*((r+v_s*t)/2./r.*rect((r + v_s*t)/2/R_s)+ ...
    (r-v_s*t)/2./r.*rect((r - v_s*t)/2/R_s)).*u(t);
end

function out = rect(x)
out = abs(x) < 1/2;
end

function out = u(t)
out = t >= 0;
end