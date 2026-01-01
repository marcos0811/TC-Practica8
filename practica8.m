    clc;
    R = 0.635;
    L = 0.0883;
    ki = 9.43e-3;
    kb = 1010;
    J = 330e3;
    B = 1e-3;
    
    num = ki/(L*J);
    
    den = [1 (B/J + R/L) (R*B+ki*kb)/(L*J)];
    polos = roots(den);
    
    G = tf(num,den);
    
    %%
    figure;
    step(G);
    
    figure;
    rlocus(G);
    
    %%
    
    mp = 0.1; ts = 1;
    
    zera = log(1/mp)/sqrt(pi^2+log(1/mp)^2);
    wm = 4/(ts*zera);
    
    ec = [1 2*zera*wm wm^2];
    ra_ec = roots(ec);
    figure;
    rlocus(G);
    hold on;
    plot( real(ra_ec(1)) , imag(ra_ec(1)), 'rx','LineWidth',2)
    plot(real(ra_ec(2)), imag(ra_ec(2)), 'rx','LineWidth',2)
    ylim([-6 6]);
    %%
    angulo1 = 180 + atand(imag(ra_ec(1))/(-4-polos(2)));
    angulo4 = 180 - angulo1;
    poloz = -4 - imag(ra_ec(1))/tand(angulo4);
    ceroz = polos(1);
    
    numc = [1 -ceroz];
    denc = [1 -poloz];
    Gc = tf(numc,denc);
    
    figure;
    pzmap(G)
    hold on;
    plot( real(ra_ec(1)) , imag(ra_ec(1)), 'rx','LineWidth',2)
    plot(real(ra_ec(2)), imag(ra_ec(2)), 'rx','LineWidth',2)
    plot( ceroz , 0, 'ro')
    plot(poloz, 0, 'rx')
    ylim([-6 6]);
    hold off;
    
    G_n = Gc*G;
    figure;
    rlocus(G_n)
    hold on;
    plot( real(ra_ec(1)) , imag(ra_ec(1)), 'rx','LineWidth',2)
    plot(real(ra_ec(2)), imag(ra_ec(2)), 'rx','LineWidth',2)
    ylim([-6 6]);
    
    %%
    H = kb; 
    G2 = series(Gc,G,H);
    
    mag_L = abs( evalfr(G2, ra_ec(1)) );
    Kc = 1 / mag_L;
    
    Gc_final = series(Kc,Gc);
    
    Gf = feedback(Gc_final * G, H);
    
    T_original = feedback(G, H); 
    figure;
    rlocus(Gf)
    
    figure;
    step(Gf);

    title('Respuesta al Escalón del Sistema Compensado');
    grid on;
