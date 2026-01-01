clc;
R = 22;
L = 500e-6;
C = 220e-6;

num = 1/(L*C);
den = [1 (R/L) 1/(L*C)];
polos = roots(den);
G = tf(num,den);

%%
figure;
step(G);
title('Respuesta Planta Original');
figure;
rlocus(G);

%%
% 2. Calculo de Polos Deseados (Target)
mp = 0.25; 
ts = 0.05;
zera = log(1/mp)/sqrt(pi^2+log(1/mp)^2);
wm = 4/(ts*zera);
ec = [1 2*zera*wm wm^2];
ra_ec = roots(ec);

figure;
rlocus(G);
hold on;
plot( real(ra_ec(1)) , imag(ra_ec(1)), 'rx','LineWidth',2)
plot(real(ra_ec(2)), imag(ra_ec(2)), 'rx','LineWidth',2)
xlim([-1000 100]); 
ylim([-1000 1000]);

%%
%diseno del compensador

angulo1 = 180 + atand(imag(ra_ec(1))/( real(ra_ec(1)) - polos(2) ));
angulo4 = 180 - angulo1;

poloz = real(ra_ec(1)) - imag(ra_ec(1))/tand(angulo4);
ceroz = abs(polos(1)); 
numc = [1 ceroz]; 
denc = [1 -poloz]; 
Gc = tf(numc,denc);

figure;
pzmap(G)
hold on;
plot( real(ra_ec(1)) , imag(ra_ec(1)), 'rx','LineWidth',2)
plot( -ceroz , 0, 'ro') 
plot(poloz, 0, 'rx')    
hold off;

%%
% 4. Calculo de Ganancia K con evalfr
H = 1; 
G2 = Gc * G * H;

mag_L = abs( evalfr(G2, ra_ec(1)) );
Kc = 1 / mag_L;

Gc_final = Kc * Gc;
Gf = feedback(Gc_final * G, H);

figure;
step(Gf);
title('Respuesta al Escalón - Reto RLC');
grid on;

stepinfo(Gf)
