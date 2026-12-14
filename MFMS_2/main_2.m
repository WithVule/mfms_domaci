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

back_projection = compute_back_projection(sinogram, theta, ds, dx, dy, m);

figure;
subplot(1, 3, 1);
imagesc(x, y, back_projection);
set(gca, 'YDir', 'normal');
colormap gray;
colorbar;
xlabel('x [cm]');
ylabel('y [cm]');
title('Back projection');
axis image;
axis tight;
axis square;

% FBP sa ramp i Ram-Lak filtrom
rec_ramp = fbp(sinogram, theta, ds, dx, dy, m, 'ramp');
rec_ramlak = fbp(sinogram, theta, ds, dx, dy, m, 'ram-lak');

subplot(1, 3, 2);
imagesc(x, y, rec_ramp);
set(gca, 'YDir', 'normal');
axis image;
colormap gray;
colorbar;
xlabel('x [cm]');
ylabel('y [cm]');
title('FBP - ramp |\omega|');

subplot(1, 3, 3);
imagesc(x, y, rec_ramlak);
set(gca, 'YDir', 'normal');
axis image;
colormap gray;
colorbar;
xlabel('x [cm]');
ylabel('y [cm]');
title('FBP - Ram-Lak');


function rec = fbp(sinogram, theta, ds, dx, dy, m, filter)
    Wn = 1/(2*ds); % Nyquist frekvencija
    nfft = 2^nextpow2(2*m - 1);
    dW = 2*Wn/m;
    omega = ((-nfft/2):(nfft/2 - 1)) * dW; % frekvencijska osa preko celog nfft opsega

    if strcmpi(string(filter), "ramp")
        R_w = abs(omega); % idealni ramp se produzava preko Nyquist radi prikaza defekta
    else
        R_w = abs(omega) .* (abs(omega) <= Wn); % Ram-Lak filter
    end

    R_w = fftshift(R_w(:));
    filtered = real(ifft(fft(sinogram, nfft, 1) .* R_w, nfft, 1));
    filtered = filtered(1:m, :);

    rec = compute_back_projection(filtered, theta, ds, dx, dy, m);
end

function back_projection = compute_back_projection(sinogram, theta, ds, dx, dy, m)
    theta = theta(:).'; % 1 x N
    c = cosd(theta); % 1 x N
    sn = sind(theta); % 1 x N

    x = ((1:m) - m/2) * dx; % 1 x m
    y = ((1:m) - m/2) * dy; % 1 x m
    [X, Y] = meshgrid(x, y); % m x m, redovi su y, kolone su x

    s = ((1:m) - m/2) * ds; % 1 x m

    back_projection = zeros(m, m);
    for i = 1:numel(theta)
        s_query = X * c(i) + Y * sn(i); % s koordinata svakog piksela za ugao theta(i)

        % Diskretna interpolacija: nalazimo susedne detektorske celije i
        % tezine racunamo iz udaljenosti projektovane tacke od njih.
        pos = (s_query - s(1)) / ds + 1; % pozicija u indeksima detektora
        valid = pos >= 1 & pos <= m;

        idx = floor(pos);
        idx(idx < 1) = 1;
        idx(idx > m - 1) = m - 1;

        d_left = s_query - s(idx); % udaljenost od leve detektorske celije
        w_right = d_left / ds; % udeo desne celije
        w_left = 1 - w_right; % udeo leve celije

        p_i = sinogram(:, i);
        val_i = w_left .* p_i(idx) + w_right .* p_i(idx + 1);
        val_i(~valid) = 0; % van detektora doprinos je nula

        N = size(theta, 2);
        back_projection = back_projection + 1/N * val_i;
    end
end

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