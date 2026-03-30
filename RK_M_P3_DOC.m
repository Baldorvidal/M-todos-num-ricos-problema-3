clc; clear; close all;

f1 = @(t,x1,x2) -x1 - 2*x2 + t.^2;
f2 = @(t,x1,x2) 0.5*x1 + 2*x2 + t;

x1ex = @(t) 2*t.^2 - 4*t + 8 ...
    - ((9*sqrt(5)+25)/5)*exp(((1-sqrt(5))/2)*t) ...
    - ((25-9*sqrt(5))/5)*exp(((1+sqrt(5))/2)*t);

x2ex = @(t) -0.5*t.^2 - 2 ...
    + ((sqrt(5)+15)/10)*exp(((1-sqrt(5))/2)*t) ...
    + ((15-sqrt(5))/10)*exp(((1+sqrt(5))/2)*t);

t0 = 0; 
tf = 2;
x10 = -2;
x20 = 1;
H = [0.05 0.005 0.001];

fprintf('\n                    METODO DE RUNGE-KUTTA-MERSON\n');
fprintf('---------------------------------------------------------------------------------------------------\n');
fprintf('%8s %18s %18s %18s %18s %18s %18s\n', ...
    'h','x1_aprox(tf)','x1_exacta(tf)','error x1','x2_aprox(tf)','x2_exacta(tf)','error x2');
fprintf('---------------------------------------------------------------------------------------------------\n');

tt = linspace(t0,tf,2000);

figure(1);
hold on; grid on;
plot(tt,x1ex(tt),'k','LineWidth',2);
leg1 = {'Exacta'};

figure(2);
hold on; grid on;
plot(tt,x2ex(tt),'k','LineWidth',2);
leg2 = {'Exacta'};

figure(3);
hold on; grid on;
plot(tt,x1ex(tt),'k--','LineWidth',2);
plot(tt,x2ex(tt),'k','LineWidth',2);
leg3 = {'x_1 exacta','x_2 exacta'};

estilos = {'ro-','b*-','g^-'};

for m = 1:length(H)

    h = H(m);
    N = round((tf-t0)/h);

    t = zeros(N+1,1);
    x1 = zeros(N+1,1);
    x2 = zeros(N+1,1);

    t(1) = t0;
    x1(1) = x10;
    x2(1) = x20;

    for i = 1:N
        ti = t(i);
        x1i = x1(i);
        x2i = x2(i);

        k1_1 = h*f1(ti,x1i,x2i);
        k1_2 = h*f2(ti,x1i,x2i);

        k2_1 = h*f1(ti+h/3, x1i+k1_1/3, x2i+k1_2/3);
        k2_2 = h*f2(ti+h/3, x1i+k1_1/3, x2i+k1_2/3);

        k3_1 = h*f1(ti+h/3, x1i+k1_1/6+k2_1/6, x2i+k1_2/6+k2_2/6);
        k3_2 = h*f2(ti+h/3, x1i+k1_1/6+k2_1/6, x2i+k1_2/6+k2_2/6);

        k4_1 = h*f1(ti+h/2, x1i+k1_1/8+3*k3_1/8, x2i+k1_2/8+3*k3_2/8);
        k4_2 = h*f2(ti+h/2, x1i+k1_1/8+3*k3_1/8, x2i+k1_2/8+3*k3_2/8);

        k5_1 = h*f1(ti+h, x1i+k1_1/2-3*k3_1/2+2*k4_1, x2i+k1_2/2-3*k3_2/2+2*k4_2);
        k5_2 = h*f2(ti+h, x1i+k1_1/2-3*k3_1/2+2*k4_1, x2i+k1_2/2-3*k3_2/2+2*k4_2);

        x1(i+1) = x1i + k1_1/6 + 2*k4_1/3 + k5_1/6;
        x2(i+1) = x2i + k1_2/6 + 2*k4_2/3 + k5_2/6;
        t(i+1) = ti + h;
    end

    x1_exact = x1ex(tf);
    x2_exact = x2ex(tf);
    error1 = abs(x1_exact - x1(end));
    error2 = abs(x2_exact - x2(end));

    fprintf('%8.4f %18.10f %18.10f %18.2e %18.10f %18.10f %18.2e\n', ...
        h, x1(end), x1_exact, error1, x2(end), x2_exact, error2);

    figure(1);
    plot(t,x1,estilos{m},'LineWidth',1.5);
    leg1{end+1} = ['h = ', num2str(h)];

    figure(2);
    plot(t,x2,estilos{m},'LineWidth',1.5);
    leg2{end+1} = ['h = ', num2str(h)];

    figure(3);
    plot(t,x1,estilos{m},'LineWidth',1.5);
    plot(t,x2,[estilos{m}(1) '--'],'LineWidth',1.5);
    leg3{end+1} = ['x_1, h = ', num2str(h)];
    leg3{end+1} = ['x_2, h = ', num2str(h)];
end

fprintf('---------------------------------------------------------------------------------------------------\n');

figure(1);
title('Metodo de Runge-Kutta-Merson para x_1');
xlabel('t');
ylabel('x_1(t)');
legend(leg1,'Location','best');

figure(2);
title('Metodo de Runge-Kutta-Merson para x_2');
xlabel('t');
ylabel('x_2(t)');
legend(leg2,'Location','best');

figure(3);
title('x_1 y x_2 juntas con Runge-Kutta-Merson');
xlabel('t');
ylabel('x_1(t), x_2(t)');
legend(leg3,'Location','best');