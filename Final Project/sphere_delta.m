% Photoacoustic signal from a homogeneously heated slab
% Use SI units
clear all

v_s    = 1500;        % speed of sound (m/s)
p_0    = 1;           % initial pressure
R_s    = 1E-3;        % slab thickness (m)
sigma  = 1e-7;        % Std of pulse (s)
r_max  = 3;
r      = linspace(0.001, r_max, 2000)*R_s;
num_t  = 100;
t = linspace(-1*sigma, r_max*R_s/v_s+5*sigma, num_t);
% dt = (r_max*R_s/v_s+6*sigma)/(num_t-1);

[r_delta, t_delta] = meshgrid(r, t);
p_delta = p_sphere(p_0,v_s,R_s,r_delta,t_delta);
% source = exp(-t'.^2/2/sigma^2)/sqrt(2*pi)/sigma;
% 
% p_gauss = conv2(p_delta, source*dt, 'same');

v = VideoWriter('sphere_delta.mp4', 'MPEG-4');
v.FrameRate = 10;
open(v);
figure;

plot_handle = plot(r_delta(1,:), p_delta(1,:));
xlim([0,r_max*R_s])
ylim([-p_0*1.5,p_0*1.5])
writeVideo(v, getframe(gcf));

for i = 2:num_t
    title(t(i))
    plot_handle.XData = r_delta(i,:);
    plot_handle.YData = p_delta(i,:);
    drawnow;
    writeVideo(v, getframe(gcf));
end
close(v);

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