% Author: Garrett Kunkler
%         Debugging with Claude Opus 5.5
% Date Created: 12/6/2026
% Data Modified: 12/7/2026
clear all

% Shared constants
v_s    = 1500;        % speed of sound (m/s)
p_0    = 1;           % initial pressure
sigma  = 1e-7;        % Std of pulse (s)
num_t  = 500;         % Number of time steps
num_plots = 4;
source_width = 1E-3;     % Shared source length
common_axis_scale = 3;
frame_rate = 20;

% Slab constants
d      = source_width;        % slab thickness (m)
z_max  = common_axis_scale*d;
z      = linspace(-z_max, z_max, 2000);

% Sphere constants
R_s    = source_width;        % Sphere radius (m)
r_max  = common_axis_scale*R_s;
r      = linspace(1e-5, r_max, 2000);

% Simulation time duration
t_max = source_width*common_axis_scale/v_s;
t_delta = linspace(-1*sigma, t_max+5*sigma, num_t);
dt_delta = (source_width*common_axis_scale/v_s+6*sigma)/(num_t-1);
t_capture_delta = [0,t_max/4,t_max/2,t_max*3/4];
t_gauss = linspace(-10*sigma, t_max+5*sigma, num_t);
dt_gauss = (source_width*common_axis_scale/v_s+15*sigma)/(num_t-1);
t_capture_gauss = [0,t_max/4,t_max/2,t_max*3/4];
t_source = linspace(-7.5*sigma-t_max/2,7.5*sigma+t_max/2, num_t);
source = exp(-t_source'.^2/2/sigma^2)/sqrt(2*pi)/sigma;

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
video_delta_slab = VideoWriter('slab_delta.mp4', 'MPEG-4');
video_delta_slab.FrameRate = frame_rate;
open(video_delta_slab);
figure_delta_slab = figure;
handle_delta_slab = plot([0],[0]);
ax_delta_slab = gca;
format_slab(ax_delta_slab, z_max/d,0)

video_delta_sphere = VideoWriter('sphere_delta.mp4', 'MPEG-4');
video_delta_sphere.FrameRate = frame_rate;
open(video_delta_sphere);
figure_delta_sphere = figure;
handle_delta_sphere = plot([0],[0]);
ax_delta_sphere = gca;
format_sphere(ax_delta_sphere, r_max/R_s, 0)

figure;
layout_delta_slab = tiledlayout(1,4);
figure;
layout_delta_sphere = tiledlayout(1,4);
i_delta = 1;
for i = 1:num_t
    
    handle_delta_slab.XData = z_delta_slab(i,:)/d;
    handle_delta_slab.YData = p_delta_slab(i,:)/p_0;
    format_slab(ax_delta_slab, z_max/d, t_delta(i)/source_width*v_s)
    handle_delta_sphere.XData = r_delta_sphere(i,:)/R_s;
    handle_delta_sphere.YData = p_delta_sphere(i,:)/p_0;
    format_sphere(ax_delta_sphere, r_max/R_s, t_delta(i)/source_width*v_s)
    drawnow;
    writeVideo(video_delta_slab, getframe(figure_delta_slab));
    writeVideo(video_delta_sphere, getframe(figure_delta_sphere));

    if i_delta > numel(t_capture_delta)
        continue
    end

    if t_delta(i) > t_capture_delta(i_delta)
        ax1 = nexttile(layout_delta_slab, i_delta);
        plot(ax1, z_delta_slab(i,:)/d, p_delta_slab(i,:)/p_0);
        format_slab(ax1, z_max/d, t_capture_delta(i_delta)/source_width*v_s);
        ax2 = nexttile(layout_delta_sphere, i_delta);
        plot(ax2, r_delta_sphere(i,:)/R_s, p_delta_sphere(i,:)/p_0);
        format_sphere(ax2, r_max/R_s, t_capture_delta(i_delta)/source_width*v_s)
        i_delta = i_delta+1;
    end
    
end
close(video_delta_slab);
close(video_delta_sphere);

% Plot Gaussian responses
video_gauss_slab = VideoWriter('slab_gauss.mp4', 'MPEG-4');
video_gauss_slab.FrameRate = frame_rate;
open(video_gauss_slab);
figure_gauss_slab = figure;
handle_gauss_slab = plot([0],[0]);
ax_gauss_slab = gca;
format_slab(ax_gauss_slab, z_max/d, 0)

video_gauss_sphere = VideoWriter('sphere_gauss.mp4', 'MPEG-4');
video_gauss_sphere.FrameRate = frame_rate;
open(video_gauss_sphere);
figure_gauss_sphere = figure;
handle_gauss_sphere = plot([0],[0]);
ax_gauss_sphere = gca;
format_sphere(ax_gauss_sphere, r_max/R_s, 0)

figure;
layout_gauss_slab = tiledlayout(1,4);
figure;
layout_gauss_sphere = tiledlayout(1,4);
i_gauss = 1;
for i = 1:num_t
    if t_gauss(i) > -5*sigma
        handle_gauss_slab.XData = z_gauss_slab(i,:)/d;
        handle_gauss_slab.YData = p_gauss_slab(i,:)/p_0;
        format_slab(ax_gauss_slab, z_max/d, t_gauss(i)/source_width*v_s)
        handle_gauss_sphere.XData = r_gauss_sphere(i,:)/R_s;
        handle_gauss_sphere.YData = p_gauss_sphere(i,:)/p_0;
        format_sphere(ax_gauss_sphere, r_max/R_s, t_gauss(i)/source_width*v_s)
        drawnow;
        writeVideo(video_gauss_slab, getframe(figure_gauss_slab));
        writeVideo(video_gauss_sphere, getframe(figure_gauss_sphere));
    end

    if i_gauss > numel(t_capture_gauss)
        continue
    end

    if t_gauss(i) > t_capture_gauss(i_gauss)
        ax1 = nexttile(layout_gauss_slab, i_gauss);
        plot(ax1, z_gauss_slab(i,:)/d, p_gauss_slab(i,:)/p_0);
        format_slab(ax1, z_max/d, t_capture_gauss(i_gauss)/source_width*v_s);
        ax2 = nexttile(layout_gauss_sphere, i_gauss);
        plot(ax2, r_gauss_sphere(i,:)/R_s, p_gauss_sphere(i,:)/p_0);
        format_sphere(ax2, r_max/R_s, t_capture_gauss(i_gauss)/source_width*v_s)
        i_gauss = i_gauss+1;
    end
    
end
close(video_gauss_slab);
close(video_gauss_sphere);

function format_slab(ax, z_max, t)
    title(ax, sprintf('t = %.2f d/v_s', t))
    xlim(ax, [-z_max,z_max])
    ylim(ax, [-0.5, 1.5])
    xlabel(ax, "z/d")
    ylabel(ax, "p/p_0")
end

function format_sphere(ax, r_max, t)
    title(ax, sprintf('t = %.2f R_s/v_s', t))
    xlim(ax, [0,r_max])
    ylim(ax, [-1.5, 1.5])
    xlabel(ax, "r/R_s")
    ylabel(ax, "p/p_0")
end

function out = p_slab(p_0,v_s,d,z,t)
out = p_0/2*(rect((z + v_s*t)/d)+ ...
    rect((z - v_s*t)/d)).*u(t);
end

function out = p_sphere(p_0,v_s,R_s,r,t)
out = p_0./r.*((r+v_s*t)/2.*rect((r + v_s*t)/2/R_s)+ ...
    (r-v_s*t)/2.*rect((r - v_s*t)/2/R_s)).*u(t);
end

function out = rect(x)
out = abs(x) < 1/2;
end

function out = u(t)
out = t >= 0;
end