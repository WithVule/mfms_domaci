clear;
clc;
close all;

M = 512;
ds = 0.5; 

ref = 1; % Referentni fantom

MTF = cell(16,1);
W = cell(16,1);
alpha_deg = zeros(16,1);
C = zeros(16,1);
sigma1 = zeros(16,1);
sigma2 = zeros(16,1);
zamucenje = zeros(16,1);
tip = strings(16,1);

for f = 1:16

    naziv = sprintf('fantom%02d.bmp',f);
    I = double(imread(naziv));
    Is = movmean(I,5,2);
    [~,idx] = max(abs(diff(Is,1,2)),[],2);
    y = (1:M)';
    valid = idx > 5 & idx < M-5;
    if nnz(valid) < 10
        valid = true(M,1);
    end
    p = polyfit(y(valid),idx(valid),1);
    %ostavio sam tvoj nacin pronalazenja ivice, ali mi polyfit deluje lakse
    %za pronalazenje ugla
    k = p(1);
    alpha = atan(abs(k));
    alpha_deg(f,1) = rad2deg(alpha);

    x_ivice = round(polyval(p,250)); %sto se kontrasta, Dimitrije je rekao da mozemo samo random regiju na crnom i na belom da uporedimo
    x_ivice = min(max(x_ivice,111),M-110);
    x1 = x_ivice - 100;
    x2 = x_ivice + 100;

    regija1 = I(240:260,x1-10:x1+10);
    regija2 = I(240:260,x2-10:x2+10);

    I1 = mean(regija1(:)); %imamo dve regije 21x21 i uzimamo srednju vrednost svih piksela unutra
    I2 = mean(regija2(:));

    C(f,1) = abs(I1-I2)/(I1+I2); %kontrast

    sigma1(f,1) = std(regija1(:)); %std vraca standardnu devijaciju piksela od srednje vrednosti unutar regije, tj. dobijamo sum
    sigma2(f,1) = std(regija2(:));

    if alpha_deg(f) < 1

        tip(f,1) = "Ravna";

        N = 1;
        dx = ds;
        alpha = 0;

        ESF = I(250,:);

    else

        tip(f,1) = "Kosa";

        dx = ds*abs(k);
        N = floor(ds/dx);
        N = max(1,min(N,M-250));

        redovi = I(250:250+N-1,:);

        if k > 0 
            redovi = flipud(redovi);
        end

        ESF = reshape(redovi,1,[]); %ovo sam ostavio isto 

        dx = ds/N;

    end

    x = (0:length(ESF)-1)*dx*cos(alpha);
    ESFn = (ESF-I1)/(I2-I1);
    ESFn = savgol_smooth(ESFn,2*N+1,3);

    center = round((x_ivice-1)*N + N/2);
    halfWd = 20*N;
    idxRange = max(1,center-halfWd):min(length(ESFn),center+halfWd);
    [~,i10] = min(abs(ESFn(idxRange)-0.1));
    [~,i90] = min(abs(ESFn(idxRange)-0.9));
    zamucenje(f,1) = abs(x(idxRange(i90))-x(idxRange(i10)));
    
    LSF = diff(ESFn)/(dx*cos(alpha));
    L = length(LSF);
    centerL = round((x_ivice-1)*N + N/2);
    halfL = 50*N;
    lo = max(1,centerL-halfL);
    hi = min(L,centerL+halfL);
    seg = LSF(lo:hi);
    n = numel(seg);
    if n > 1
        seg = seg .* (0.5*(1-cos(2*pi*(0:n-1)/(n-1))));
    end
    LSFw = zeros(1,L);
    LSFw(lo:hi) = seg;

    y = fft(LSFw);
    n0 = floor(L/2)+1;
    m = abs(y(1:n0));
    if m(1) > 0
        m = m/m(1);
    end
    dw = 1/(L*dx*cos(alpha));
    w = (0:n0-1)*dw;

    MTF{f} = m;
    W{f} = w;

    %% Cuvanje rezultata


    %% Prikaz referentnog fantoma

    if f == ref

        figure;
        imagesc(I);
        colormap gray;
        axis image;
        title('Referentni fantom');

        figure;
        plot(x,ESF);
        title('ESF');
        xlabel('x [mm]');
        grid on;

        figure;
        plot(x(1:end-1),LSF);
        title('LSF');
        xlabel('x [mm]');
        grid on;

    end

end



%% Tabela osobina svih fantoma

fantom = (1:16)';

T = table(fantom,tip,alpha_deg,C,sigma1,sigma2,zamucenje);

disp(T);

%% Izbor fantoma za poredjenje

poredi(1) = input('Fantom sa drugacijim nagibom: ');
poredi(2) = input('Fantom sa drugacijim kontrastom: ');
poredi(3) = input('Fantom sa drugacijim sumom: ');
poredi(4) = input('Fantom sa drugacijim zamucenjem: ');

%% Idealna MTF

wN = 1/(2*ds);

w_ideal = linspace(0,max([W{:}]),2000);

m_ideal = ones(size(w_ideal));

m_ideal(2:end) = abs(sin(pi*ds*w_ideal(2:end)) ...
                  ./(pi*ds*w_ideal(2:end)));

m_ideal = m_ideal/max(m_ideal);

m_ideal = m_ideal .* (m_ideal <= max(m_ideal)/10); % promeni da se izgubi posle 10 odsto

%% Prikaz cetiri grafika

nazivi = ["Uticaj nagiba","Uticaj kontrasta", ...
          "Uticaj suma","Uticaj zamucenja"];

for j = 1:4

    f = poredi(j);

    figure;

    plot(W{ref},MTF{ref});
    hold on;

    plot(w_ideal,m_ideal);
    plot(W{f},MTF{f});

    xline(wN,'--');
    yline(0.1,'--');

    xlim([0,max([W{ref},W{f}])]);
    ylim([0 1.1]);

    title(nazivi(j));

    xlabel('Prostorna frekvencija [ciklusa/mm]');
    ylabel('MTF');

    legend(sprintf('Fantom %02d',ref), ...
           'Idealan sistem', ...
           sprintf('Fantom %02d',f), ...
           'Nikvistova frekvencija', ...
           'MTF = 0.1');

    grid on;

end

function y = savgol_smooth(x, win, order)
    if win < 5
        y = x;
        return;
    end
    if mod(win,2) == 0
        win = win + 1;
    end
    half = (win-1)/2;
    t = (-half:half)';
    A = zeros(win,order+1);
    for p = 0:order
        A(:,p+1) = t.^p;
    end
    c = pinv(A);
    c0 = c(1,:);
    xp = [fliplr(x(2:half+1)), x, fliplr(x(end-half:end-1))];
    y = reshape(conv(xp,c0,'valid'),size(x));
end
