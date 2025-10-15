%% ZADANIE.M
clear
r_bili = 2.85;

dlugosc_stolu = 224;
wysokosc_stolu = 112;

x_zoltej = 190;
y_zoltej = 40;

y_czerwonej = 70;

x_bialej = 20;
y_bialej = 40;

y_odbicia = wysokosc_stolu - r_bili;

% położenie bili białej przy zderzeniu z żółtą
tangens_ruchu_zolta_kieszen = y_zoltej/(dlugosc_stolu - x_zoltej);
x_biala_zolta = x_zoltej - 2*r_bili*cos(atan(tangens_ruchu_zolta_kieszen));
y_biala_zolta = 2*r_bili*sin(atan(tangens_ruchu_zolta_kieszen)) + y_zoltej;

% nieliniowa funkcja znajdująca współrzędną x
fun = @(x) ...
    (x_biala_zolta - 42./x.*(y_odbicia - y_biala_zolta) - x - 2*r_bili*cos(atan(42./x))).^2 + ...
    2*(y_odbicia - y_czerwonej + 2*r_bili*sin(atan(42./x))).^2 + ...
    (x + 2*r_bili*cos(atan(42./x)) - r_bili*x/42).^2 - ...
    (x_biala_zolta - 42./x.*(y_odbicia - y_biala_zolta) - r_bili*x/42).^2;

%% 1. Funkcja starter (bracketing)
function [x0,x1] = starter(fun, xmin, xmax, N)
    xs = linspace(xmin, xmax, N);
    fs = arrayfun(fun, xs);
    for k = 1:N-1
        if fs(k) == 0
            x0 = xs(k); x1 = xs(k);
            return
        elseif fs(k)*fs(k+1) < 0
            x0 = xs(k); x1 = xs(k+1);
            return
        end
    end
    [~, idx] = min(abs(fs));
    eps0 = eps(xs(idx));
    x0 = xs(idx) - eps0;
    x1 = xs(idx) + eps0;
end

%% Parametry przedziału
xmin = r_bili;
xmax = x_biala_zolta - 2*r_bili;
N    = 200;

%% 2. fzero z automatycznym doborem przedziału
[x0, x1] = starter(fun, xmin, xmax, N);
fprintf('\n\n=== fzero ===\n');
x_czerwonej = fzero(fun, [x0, x1]);
[x_biala_czerwona, y_biala_czerwona, x_odbicia, y_odbicia] = compute_punkty(x_czerwonej);
testRozwiazania(wysokosc_stolu, x_czerwonej, y_czerwonej, ...
                x_biala_czerwona, y_biala_czerwona, ...
                x_odbicia, y_odbicia, ...
                x_biala_zolta, y_biala_zolta);
fprintf('Wynik fzero: %.6f\n', x_czerwonej);

%% 3. Reguła Falsi
[x0, x1] = starter(fun, xmin, xmax, N);
fprintf('\n\n=== Regula Falsi ===\n');
x_czerwonej = regulaFalsi(fun, x0, x1, 1e-12);
[x_biala_czerwona, y_biala_czerwona, x_odbicia, y_odbicia] = compute_punkty(x_czerwonej);
testRozwiazania(wysokosc_stolu, x_czerwonej, y_czerwonej, ...
                x_biala_czerwona, y_biala_czerwona, ...
                x_odbicia, y_odbicia, ...
                x_biala_zolta, y_biala_zolta);
fprintf('Wynik Regula Falsi: %.6f\n', x_czerwonej);

%% 4. Metoda Müllera
[x0, x1] = starter(fun, xmin, xmax, N);
x_start = (x0 + x1)/2;
fprintf('\n\n=== Metoda Mullera ===\n');
x_czerwonej = metodaMullera(fun, 0.1, x_start, 1e-12);
[x_biala_czerwona, y_biala_czerwona, x_odbicia, y_odbicia] = compute_punkty(x_czerwonej);
testRozwiazania(wysokosc_stolu, x_czerwonej, y_czerwonej, ...
                x_biala_czerwona, y_biala_czerwona, ...
                x_odbicia, y_odbicia, ...
                x_biala_zolta, y_biala_zolta);
fprintf('Wynik Mullera: %.6f\n', x_czerwonej);

%% --- Pomocnicze funkcje ---
function [x_biala_czerwona, y_biala_czerwona, x_odbicia, y_odbicia] = compute_punkty(x_czerwonej)
    r = 2.85; H = 112;
    y_czer = 70; y_obd = H - r;
    x_biala_czerwona = 2*r*cos(atan(42/x_czerwonej)) + x_czerwonej;
    y_biala_czerwona = y_czer - 2*r*sin(atan(42/x_czerwonej));
    global x_biala_zolta y_biala_zolta
    x_odbicia = (x_biala_zolta*y_obd - x_biala_zolta*y_biala_czerwona + ...
                 x_biala_czerwona*y_obd - x_biala_czerwona*y_biala_zolta) / ...
                (2*y_obd - y_biala_zolta - y_biala_czerwona);
    y_odbicia = y_obd;
end

function testRozwiazania(~, x_czerwonej, y_czerwonej, ...
                         x_biala_czerwona, y_biala_czerwona, ...
                         x_odbicia, y_odbicia, ...
                         x_biala_zolta, y_biala_zolta)
    wektor_u_o = [x_odbicia - x_biala_czerwona; y_odbicia - y_biala_czerwona];
    wektor_c_k = [x_czerwonej - x_biala_czerwona; y_czerwonej - y_biala_czerwona];
    wektor_o_norm = [0; -10];
    wektor_o_z = [x_biala_zolta - x_odbicia; y_biala_zolta - y_odbicia];
    
    katuo    = rad2deg(subspace(wektor_c_k, wektor_u_o));
    kat_bc_o = rad2deg(subspace(wektor_o_norm, wektor_u_o));
    kat_bz_o = rad2deg(subspace(wektor_o_norm, wektor_o_z));
    
    fprintf('\n Test kąta odbicia po zderzeniu biała-czerwona: ');
    if abs(katuo - 90) < 1e-5, fprintf(1,'Pass\n');
    else              fprintf(2,'Fail (%.5f°)\n', katuo); end

    fprintf(' Test kąta odbicia od bandy: ');
    if abs(kat_bc_o - kat_bz_o) < 1e-5, fprintf(1,'Pass\n');
    else fprintf(2,'Fail (%.5f° vs %.5f°)\n', kat_bc_o, kat_bz_o); end
end

function x_czerwonej = regulaFalsi(funkcja, x_p, x_k, tol)
    blad = Inf;
    f_p = funkcja(x_p);
    x = (x_p * funkcja(x_k) - x_k * f_p) / (funkcja(x_k) - f_p);
    while blad > tol
        f_x = funkcja(x);
        x_n = x - (x - x_p)/(f_x - f_p)*f_x;
        blad = abs((x_n - x)/x);
        x_p = x; f_p = f_x; x = x_n;
    end
    x_czerwonej = x;
end

function x_czerwonej = metodaMullera(funkcja, h, x0, tol)
    blad = Inf; x = x0;
    dp = @(x) (funkcja(x+h) - funkcja(x-h)) / (2*h);
    d2 = @(x) (funkcja(x+h) - 2*funkcja(x) + funkcja(x-h)) / h^2;
    while blad > tol
        a = 0.5*d2(x); b = dp(x); c = funkcja(x);
        delta = sqrt(b^2 - 4*a*c);
        x_n = x - (2*c)/(b + sign(b)*delta);
        blad = abs((x_n - x)/x);
        x = x_n;
    end
    x_czerwonej = x;
end
