clear; close all; clc;

SINOGRAM_FILE = 'sin1_c.TXT';

% Ucitavanje sinograma
sinogram = readmatrix(SINOGRAM_FILE);
[N, n_det] = size(sinogram); % N - broj projekcija, n_det - broj deksela

% Uglovi projekcija (od 0 do 180 stepeni)
theta = linspace(0, 180, N);

sinogram_radon = sinogram.';

% Prikaz sinograma u skali sivog od 256 tonova
figure;
imagesc(1:n_det, theta, sinogram);
set(gca, 'YDir', 'normal');
colormap(gray(256));
colorbar;
xlabel('Deksel');
ylabel('\theta [deg]');
title(sprintf('Sinogram (%d projekcija x %d deksela)', N, n_det));
axis tight;
axis square;


%% Rekonstrukcija pomocu iradon

filters = {'Ram-Lak', 'Shepp-Logan', 'Hann', 'Hamming'};
n_filters = numel(filters);

rec = cell(1, n_filters);
for i = 1:n_filters
    rec{i} = iradon(sinogram_radon, theta, filters{i});
end

% Prikaz svih rekonstrukcija
figure;
for i = 1:n_filters
    subplot(2, 2, i);
    imagesc(rec{i});
    axis image;
    colormap(gray(256));
    colorbar;
    xlabel('Piksel');
    ylabel('Piksel');
    title([filters{i} ' filter']);
end
sgtitle('Rekonstrukcija sinograma pomoci iradon za razlicite filtre');


%% Varijante sa smanjenim brojem projekcija

idx_prva_cetvrtina = 1:floor(N/4);
idx_svaka_cetvrta  = 1:4:N;

sinogram_prva_cetvrtina = sinogram(idx_prva_cetvrtina, :);
theta_prva_cetvrtina = theta(idx_prva_cetvrtina);
sinogram_svaka_cetvrta = sinogram(idx_svaka_cetvrta, :);
theta_svaka_cetvrta = theta(idx_svaka_cetvrta);

filter_varijante = 'Ram-Lak';

rec_prva_cetvrtina = iradon(sinogram_prva_cetvrtina.', theta_prva_cetvrtina, filter_varijante);
rec_svaka_cetvrta  = iradon(sinogram_svaka_cetvrta.',  theta_svaka_cetvrta,  filter_varijante);

figure;
subplot(1, 2, 1);
imagesc(rec_prva_cetvrtina);
axis image;
colormap(gray(256));
colorbar;
xlabel('Piksel');
ylabel('Piksel');
title(sprintf('Prva 1/4 projekcija (%d proj.) - %s', numel(idx_prva_cetvrtina), filter_varijante));

subplot(1, 2, 2);
imagesc(rec_svaka_cetvrta);
axis image;
colormap(gray(256));
colorbar;
xlabel('Piksel');
ylabel('Piksel');
title(sprintf('Svaka 4. projekcija (%d proj.) - %s', numel(idx_svaka_cetvrta), filter_varijante));

sgtitle('Uticaj smanjenja broja projekcija na rekonstrukciju');

%% Vrednosti piksela duz izabrane vrste za sva cetiri filtra

row_to_plot = round(size(rec{1}, 1) / 2); % uzimamo srednju

figure;
hold on;
for i = 1:n_filters
    plot(rec{i}(row_to_plot, :), 'LineWidth', 1.2);
end
hold off;
grid on;
xlabel('Piksel');
ylabel('Relativna vrednost');
title(sprintf('Vrednosti piksela duz vrste %d rekonstruisane slike', row_to_plot));
legend(filters, 'Location', 'best');
xlim([1 size(rec{1}, 2)]);
