clear;
clc;
close all;

M = 512;
ds = 0.5; 

ref = 1; % Referentni fantom

for f = 1:16

    

    naziv = sprintf('fantom%02d.bmp',f);
    I = double(imread(naziv));
    [~,idx] = max(abs(diff(I,1,2)),[],2);
    y = (1:M)';
    p = polyfit(y,idx,1);
    %ostavio sam tvoj nacin pronalazenja ivice, ali mi polyfit deluje lakse
    %za pronalazenje ugla
    k = p(1);
    alpha = atan(abs(k));
    alpha_deg(f,1) = rad2deg(alpha);

    x_ivice = round(polyval(p,250)); %sto se kontrasta, Dimitrije je rekao da mozemo samo random regiju na crnom i na belom da uporedimo
    x1 = x_ivice - 100;
    x2 = x_ivice + 100;

    regija1 = I(240:260,x1-10:x1+10);
    regija2 = I(240:260,x2-10:x2+10);

    I1 = mean(regija1(:)); %imamo dve regije 21x21 i uzimamo srednju vrednost svih piksela unutra
    I2 = mean(regija2(:));

    C(f,1) = abs(I1-I2)/(I1+I2); %kontrast

    sigma1(f,1) = std(regija1(:)); %std vraca standardnu devijaciju piksela od srednje vrednosti unutar regije, tj. dobijamo sum
    sigma2(f,1) = std(regija2(:));

    
     if alpha_deg(f) < 1 %ovaj uslov sam ja izmislio, mozemo i da menjamo, stavio sam da je sve vece od jednog stepena kosa ivica

        tip(f,1) = "Ravna";

        N = 1;
        dx = ds;
        alpha = 0;

        ESF = I(250,:);

    else

        tip(f,1) = "Kosa";

        dx = ds*abs(k);
        N = floor(ds/dx);

        redovi = I(250:250+N-1,:);

        if k > 0 
            redovi = flipud(redovi);
        end

        ESF = reshape(redovi,1,[]); %ovo sam ostavio isto 

        dx = ds/N;

    end

    x = (0:length(ESF)-1)*dx*cos(alpha);

    ESFn = (ESF-I1)/(I2-I1);
    i = (x_ivice-20)*N:(x_ivice+20)*N;
    [~,i10] = min(abs(ESFn(i)-0.1));
    [~,i90] = min(abs(ESFn(i)-0.9));
    zamucenje(f,1) = abs(x(i(i90))-x(i(i10)));
    
    LSF = diff(ESF)/(dx*cos(alpha));
    L = length(LSF);
    y = fftshift(fft(LSF));
    m = abs(y);
    n0 = floor(L/2)+1;
    m = m/m(n0);

    dw = 1/(L*dx*cos(alpha));

    w = (-floor(L/2):ceil(L/2)-1)*dw; %frekv osa
    w = w(n0:end);
    m = m(n0:end);

    
    
    
    
    % Dalje je grunt work odradio chat, runovao sam ga par puta deluje da je
    % dobro 
    %% Cuvanje rezultata


    MTF{f} = m;
    W{f} = w;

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
