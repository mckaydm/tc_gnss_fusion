%% 2D tightly coupled kalman filter (tightly coupled, pseudorange - TC-P)

% by McKay McFadden, 4/24/26

% ECEF 2d frame, theta = 0 points straight up. 
close all
% create synthetic IMU data
% jet flying at 4000 m msl at 300 m/s
t_len = 60 % s
dt = 0.01 % 100 Hz IMU
g = 9.794 % m/s^2 at 4000 m MSL
t = 0:dt:t_len;

n = numel(t);

horiz_speed = 300 % m/s
r_earth = 6371000 % m
alt_plane = 4000 % m
r = r_earth + alt_plane

omega = atan(horiz_speed / r)

theta = omega * t;
size_th = size(theta)
px = zeros(1, n);
py = zeros(1, n);
vx = zeros(1, n);
vy = zeros(1, n);
ax = zeros(1, n);
ay = zeros(1, n);

px(1) = 0;
py(1) = r;
vx(1) = horiz_speed;
vy(1) = 0;
ax(1) = -r * omega^2 * sin(omega * t(1));
ay(1) = -r * omega^2 * cos(omega * t(1));

% drone trajectory in ECEF frame
for i = (2 : n)
    px(i) = r * sin(theta(i));
    py(i) = r * cos(theta(i));
    vx(i) = r * omega * cos(theta(i));
    vy(i) = -r * omega * sin(theta(i));
    ax(i) = -r * omega^2 * sin(theta(i));
    ay(i) = -r * omega^2 * cos(theta(i));
end

a_w = [ax; ay];
a_b = zeros(2,n);
Rwb = zeros(2,2,n);

for i = (1 : n)
    Rwb(:,:,i) = [cos(theta(i)), -sin(theta(i)); 
                  sin(theta(i)), cos(theta(i))];
    a_b(:,i) = Rwb(:,:,i) * a_w(:,i);
end

% for the case with circular motion with constant speed, you could just do a_b(:,i) = [0; -r*omega^2] since it is constant


% figure;
% plot(t, py);

% create IMU measurements
%% gyro %%
ARW = 0.1 % angle random walk, deg/sqrt(hr)
sigma_g = ARW * pi / 180 / sqrt(3600); % rad/sqrt(s) used for white noise input
bias_random_walk = 0.01 % deg/hr/sqrt(hr)
sigma_bg = bias_random_walk * pi/180 / 3600 / sqrt(3600)
%% accelerometer %%
sigma_ba = 0.001; % accel bias random walk 
sigma_a = 0.01; % accel noise density

b_g = zeros(1,n);

omega_m = zeros(1,n);
a_m = zeros(2,n);
b_a = zeros(2,n);

for i = (1:n)
    noise_g = sigma_g / sqrt(dt) * randn(1,1);
    if i > 1
        b_g(i) = b_g(i-1) + sigma_bg * sqrt(dt) * randn(1,1);
    end
    omega_m(i) = omega + b_g(i) + noise_g;

    g_b = [0; -g];
    if i > 1
        b_a(:,i) = b_a(:,i-1) + sigma_ba * sqrt(dt) * randn(2,1);
    end

    noise_a = sigma_a / sqrt(dt) * randn(2,1);
    a_m(:,i) = a_b(:,i) + g_b + b_a(:,i) + noise_a;
end

x_true = [px;
          py;
          vx;
          vy;
          theta;
          omega * ones(1,n);
          b_a(1,:);
          b_a(2,:);
          b_g];


%% create satellites and simulate their range and doppler measurements
sat_alt = 20200000;  % m
omega_sat = 7.27e-5; % rad/s
theta_sat_0 = pi/4;  % satellite starting angle rads
theta_sat = theta_sat_0 + omega_sat * t;
px_sat = zeros(1, n);
py_sat = zeros(1, n);
r_sat = r_earth + sat_alt;

pr = zeros(1,n); % pseudorange in meters

for i = (1 : n) 
    px_sat(i) = r_sat * sin(theta_sat(i));
    py_sat(i) = r_sat * cos(theta_sat(i));

    pr_noise = 0.5 * randn(1,1);
    pr(i) = sqrt((px_sat(i) - px(i))^2 + (py_sat(i) - py(i))^2) + pr_noise;
end

%% extended kalman filter %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% initial estimates
P0 = diag([100, 100, 50, 50, .01, 0.05, 2, 2, .4]);
x0 = [px(1)+10, py(1)-20, vx(1)-20, vy(1)+5, theta(1)+.2, omega(1)-.1, 0, 0, 0]';
P = zeros(9,9,n);
x = zeros(9,n);

K = zeros(9,n);
H = zeros(n,9);
S = zeros(1,n);
I = eye(9);
F = zeros(9,9,n);
R = 0.7;
Q = zeros(9,9,n);

x(:,1) = x0;
P(:,:,1) = P0;

% Discrete process-noise covariances for one sample period.
Qa = (sigma_a^2 / dt) * eye(2);  % accel white noise in body axes
Qg = sigma_g^2 / dt;             % gyro white noise on theta_dot
Qba = sigma_ba^2 * dt * eye(2);  % accel bias random walk
Qbg = sigma_bg^2 * dt;           % gyro bias random walk

for i = (1 : n) 
    if i == 1
        theta_k = x0(5);
    else
        theta_k = x(5,i-1);
    end

    c = cos(theta_k);
    s = sin(theta_k);
    Rbw_k = [c, s;
            -s, c];  % body -> world

    Ga = zeros(9,2);
    Ga(1:2,:) = 0.5 * dt^2 * Rbw_k;
    Ga(3:4,:) = dt * Rbw_k;

    Gg = zeros(9,1);
    Gg(6) = 1;

    Gba = zeros(9,2);
    Gba(7:8,:) = eye(2);

    Gbg = zeros(9,1);
    Gbg(9) = 1;

    Q(:,:,i) = Ga * Qa * Ga' + Gg * Qg * Gg' + Gba * Qba * Gba' + Gbg * Qbg * Gbg';
end

for i = (2 : n)
    ux = a_m(1,i) - x(7,i);
    uy = a_m(2,i) - x(8,i);
    x(3,i) = x(3,i-1) + dt * (cos(x(5,i)) * ux - sin(x(5,i)) * uy);
    x(4,i) = x(4,i-1) + dt * (sin(x(5,i)) * ux + cos(x(5,i)) * uy);
    x(1,i) = x(1,i-1) + x(3,i) * dt;
    x(2,i) = x(2,i-1) + x(4,i) * dt;
    x(6,i) = omega_m(i) - x(9,i);
    x(5,i) = x(5,i-1) + x(6,i) * dt;
    x(7:9,i) = x(7:9,i-1);

    F(:,:,i) = diag([1,1,1,1,1,0,1,1,1]);
    F(6,9,i) = -1;
    F(1,3,i) = dt;
    F(2,4,i) = dt;
    F(3,5,i) = dt * (-sin(x(5,i)) * ux - cos(x(5,i)) * uy);
    F(4,5,i) = dt * (cos(x(5,i)) * ux - sin(x(5,i)) * uy);
    F(3,7,i) = -dt * cos(x(5,i));
    F(3,8,i) = dt * sin(x(5,i));
    F(4,7,i) = -dt * sin(x(5,i));
    F(4,8,i) = -dt * cos(x(5,i));
    F(5,6,i) = dt;

    P(:,:,i) = F(:,:,i) * P(:,:,i-1) * F(:,:,i)' + Q(:,:,i);

    H(i,:) = [(x(1,i) - px_sat(i))/pr(i), (x(2,i) - py_sat(i))/pr(i), 0, 0, 0, 0, 0, 0, 0];
    S(i) = H(i,:) * P(:,:,i) * H(i,:)' + R;
    K(:,i) = P(:,:,i) * H(i,:)' / S(i);

    x(:,i) = x(:,i) + K(:,i) * (pr(i) - sqrt((px_sat(i) - x(1,i))^2 + (py_sat(i) - x(2,i))^2));
    P(:,:,i) = (I - K(:,i) * H(i,:)) * P(:,:,i);
end

state_labels = {'x', 'y', 'xdot', 'ydot', 'theta', 'theta\_dot', 'b\_ax', 'b\_ay', 'b\_g'};

figure;
for k = 1:9
    subplot(3,3,k);
    plot(t, x_true(k,:), 'k-', 'LineWidth', 1.0);
    hold on
    plot(t, x(k,:), 'b--', 'LineWidth', 1.0);
    hold off
    grid on
    title(state_labels{k});
    axis tight
end
legend('true', 'ekf');

figure;
plot(x_true(1,:), x_true(2,:), 'k-', 'LineWidth', 1.5);
hold on
plot(x(1,:), x(2,:), 'b--', 'LineWidth', 1.5);
hold off
grid on
axis equal
xlabel('x');
ylabel('y');
title('Trajectory: True vs EKF');
legend('true', 'ekf');
