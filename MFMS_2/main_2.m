R1 = 10; % cm
R2 = 2.5; % cm
R3 = 1.2; % cm
R = [R1 R2 R3]; % cm

mu_1 = 1; % cm^-1
mu_2 = 2; % cm^-1
mu_3 = 4; % cm^-1
mu = [mu_1 mu_2 mu_3]; % cm^-1

k = 256; % broj pixela po x
l = 256; % broj pixela po y
dx = 0.1; % cm
dy = 0.1; % cm
m = 256; % broj dexela u detektoru
ds = 0.1; % cm
N = input('Unesite broj projekcija: '); % broj projekcija po uglovima od 0 do 180 stepeni
theta = linspace(0, 180, N); % niz uglova projekcija


% Prikaz funkcije objekta
x = ((1:k) - k/2) * dx;
y = ((1:l) - l/2) * dy;
[X, Y] = meshgrid(x, y);
val = object_function(X, Y, R, mu);
figure;
imagesc(x, y, val);
set(gca, 'YDir', 'normal');
axis image;
colormap gray;
colorbar;
xlabel('x [cm]');
ylabel('y [cm]');
title('Funkcija objekta');

% Racunanje sinograma
sinogram = compute_projection(theta, ds, dx, dy, m, R, mu);

% Prikaz sinograma
s = ((1:m) - m/2) * ds;
figure;
imagesc(s, theta, sinogram.');
set(gca, 'YDir', 'reverse');
colormap gray;
colorbar;
xlabel('s [cm]');
ylabel('\theta [deg]');
title('Sinogram');
axis tight;
axis square;

function proj = compute_projection(theta, ds, dx, dy, m, R, mu)
    theta = theta(:).'; % 1 x N
    c = cosd(theta); % 1 x N
    sn = sind(theta); % 1 x N
    dt = ds; % konstantan korak integracije duz zraka

    s = ((1:m) - m/2) .* ds; % 1 x m
    t = ((1:m) - m/2); % 1 x m

    S = reshape(s, m, 1, 1); % m x 1 x 1
    T = reshape(t, 1, m, 1) .* reshape(dt, 1, 1, []); % 1 x m x N
    C = reshape(c, 1, 1, []); % 1 x 1 x N
    SN = reshape(sn, 1, 1, []); % 1 x 1 x N

    X = S .* C - T .* SN; % m x m x N
    Y = S .* SN + T .* C; % m x m x N

    proj = sum(object_function(X, Y, R, mu), 2); % m x 1 x N
    proj = reshape(proj, m, []) .* dt; % m x N
end

function val = object_function(x, y, R, mu)
    val = zeros(size(x));
    val(x.^2 + y.^2 <= R(1)^2) = mu(1);
    val((x + 5).^2 + (y + 5).^2 <= R(3)^2) = mu(3);
    val((x - 5).^2 + (y - 5).^2 <= R(2)^2) = mu(2);
end