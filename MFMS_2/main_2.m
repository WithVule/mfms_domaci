R1 = 10; % cm
R2 = 2.5; % cm
R3 = 1.2; % cm

mi_1 = 1; % cm^-1
mi_2 = 2; % cm^-1
mi_3 = 4; % cm^-1

k = 256; % broj pixela po x
l = 256; % broj pixela po y
dx = 0.1; % cm
dy = 0.1; % cm
m = 256; % broj dexela u detektoru
ds = 0.1; % cm
N = input('Unesite broj projekcija: '); % broj projekcija po uglovima od 0 do 180 stepeni
theta = linspace(0, 180, N); % niz uglova projekcija

sinogram = zeros(m, N); % inicijalizacija sinograma

% Matrica objekta
val = zeros(l, k);
for i = 1:l
    for j = 1:k
        x = (j - k/2) * dx;
        y = (i - l/2) * dy;
        if (x^2 + y^2 <= R1^2)
            val(i, j) = mi_1;
        elseif ((x-12)^2 + (y-12)^2 <= R2^2) % centar je na (12, 12)
            val(i, j) = mi_2;
        elseif ((x+12)^2 + (y+12)^2 <= R3^2) % centar je na (-12, -12)
            val(i, j) = mi_3;
        else
            val(i, j) = 0;
        end
    end
end


% Funkcija za izracunavanje projekcija
function proj = compute_projection(theta, ds, dx, dy, m)
    proj = zeros(m, 1);
    for i = 1:m
        s = (i - m/2) * ds;
        for j = 1:m
            dt = -dx * sind(theta) + dy * cosd(theta);
            t = (j - m/2) * dt;
            proj(i) = proj(i) + object_function(s*cosd(theta) - t*sind(theta), s*sind(theta) - t*cosd(theta)) * dt; % Integracija po y
        end
    end
end

% nakon proracuna val, treba da se napravi comuputacija koristeci matrice (radi efikasnosti). Trebalo bi  da se iz meshovanih vrenosti x i y napravi drugi grid s i t kooridinata, koje kasnije treba overlapovati pametno (ili samo koristiti x i y za jednostavnost)

% Racunanje sinograma
for i = 1:N
    sinogram(:, i) = compute_projection(theta(i), dx, dy, m);
end


sinogram = sinogram / max(sinogram(:)); % Normalizacija sinograma