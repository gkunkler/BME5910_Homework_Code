% Photoacoustic signal from a homogeneously heated slab
% Use SI units
clear all

v_s    = 1500;        % speed of sound (m/s)
p_0    = 1;           % initial pressure
d      = 1E-3;        % slab thickness (m)
dhalf  = d/2;
sigma  = 1e-7;        % Std of pulse (s)
z_max  = 2;
z      = linspace(-z_max, z_max, 2000)*d;
num_t  = 100;
t = linspace(-10*sigma, z_max*d/v_s+5*sigma, num_t);
dt = 2*z_max*d/v_s/(num_t-1);

[z_delta, t_delta] = meshgrid(z, t);
p_delta = p_slab(p_0,v_s,d,z_delta,t_delta);
source = exp(-t'.^2/2/sigma^2)/sqrt(2*pi)/sigma;

p_gauss = conv2(p_delta, source*dt, 'same');

v = VideoWriter('slab_gaussian.mp4', 'MPEG-4');
v.FrameRate = 10;
open(v);
figure;

plot_handle = plot(z_delta(1,:), p_gauss(1,:));
xlim([-z_max*d,z_max*d])
ylim([-0.5,p_0*1.5])
writeVideo(v, getframe(gcf));

for i = 2:num_t
    title(t(i))
    plot_handle.XData = z_delta(i,:);
    plot_handle.YData = p_gauss(i,:);
    drawnow;
    writeVideo(v, getframe(gcf));
end
close(v);

function out = p_slab(p_0,v_s,d,z,t)
    out = p_0/2*(rect((z + v_s*t)/d)+ ...
                    rect((z - v_s*t)/d)).*u(t);
end

function out = rect(x)
    out = abs(x) < 1/2;
end

function out = u(t)
    out = t >= 0;
end