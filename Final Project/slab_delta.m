% Photoacoustic signal from a homogeneously heated slab
% Use SI units
clear all

v_s    = 1500;        % speed of sound (m/s)
p_0    = 1;           % initial pressure
d      = 1E-3;        % slab thickness (m)
dhalf  = d/2;
z_max  = 2;
z      = linspace(-z_max, z_max, 1000)*d;
num_t  = 100;
t_pos  = linspace(0,z_max*d/v_s,num_t);

[z_delta, t_delta] = meshgrid(z, t_pos);
p_delta = p_0/2*(rect((z_delta + v_s*t_delta)/d)+ ...
    rect((z_delta - v_s*t_delta)/d));

v = VideoWriter('slab_delta.mp4', 'MPEG-4');
v.FrameRate = 10;
open(v);
figure;

plot_handle = plot(z_delta(1,:), p_delta(1,:));
xlim([-z_max*d,z_max*d])
ylim([-0.5,p_0*1.5])
writeVideo(v, getframe(gcf));

for i = 2:num_t
    plot_handle.XData = z_delta(i,:);
    plot_handle.YData = p_delta(i,:);
    drawnow;
    writeVideo(v, getframe(gcf));
end
close(v);

function out = rect(x)

out = abs(x) < 1/2;

end