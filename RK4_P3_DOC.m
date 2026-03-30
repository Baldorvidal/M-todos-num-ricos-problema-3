clc; clear; close all;

f1 = @(t,x1,x2) -x1 - 2*x2 + t.^2;
f2 = @(t,x1,x2) 0.5*x1 + 2*x2 + t;

x1exacta = @(t) 2*t.^2 - 4*t + 8 ...
    - ((9*sqrt(5)+25)/5)*exp(((1-sqrt(5))/2)*t) ...
    - ((25-9*sqrt(5))/5)*exp(((1+sqrt(5))/2)*t);

x2exacta = @(t) -0.5*t.^2 - 2 ...
    + ((sqrt(5)+15)/10)*exp(((1-sqrt(5))/2)*t) ...
    + ((15-sqrt(5))/10)*exp(((1+sqrt(5))/2)*t);

t0 = 0;
tf = 2;
x10 = -2;
x20 = 1;
h = [0.05 0.005 0.001];

estilos = {'ro-','b*-','g^-'};

tex = linspace(t0,tf,2000);

figure(1);
hold on;
grid on;
plot(tex,x1exacta(tex),'k','LineWidth',3);
leg1 = {'Exacta'};

figure(2);
hold on;
grid on;
plot(tex,x2exacta(tex),'k','LineWidth',3);
leg2 = {'Exacta'};

figure(3);
hold on;
grid on;
plot(tex,x1exacta(tex),'k--','LineWidth',3);
plot(tex,x2exacta(tex),'k','LineWidth',3);
leg3 = {'x_1 exacta','x_2 exacta'};

fprintf('                         METODO DE RUNGE-KUTTA DE 4o ORDEN\n');
fprintf('---------------------------------------------------------------------------------------------------\n');
fprintf('%8s %18s %18s %18s %18s %18s %18s\n', ...
    'h','x1_aprox(tf)','x1_exacta(tf)','error x1','x2_aprox(tf)','x2_exacta(tf)','error x2');
fprintf('---------------------------------------------------------------------------------------------------\n');

for m = 1:length(h)
    hi = h(m);
    N = round((tf-t0)/hi);

    t = zeros(1,N+1);
    x1 = zeros(1,N+1);
    x2 = zeros(1,N+1);

    t(1) = t0;
    x1(1) = x10;
    x2(1) = x20;

    for i = 1:N
        tn = t(i);
        x1n = x1(i);
        x2n = x2(i);

        k1_1 = f1(tn,x1n,x2n);
        k1_2 = f2(tn,x1n,x2n);

        k2_1 = f1(tn+hi/2, x1n+(hi/2)*k1_1, x2n+(hi/2)*k1_2);
        k2_2 = f2(tn+hi/2, x1n+(hi/2)*k1_1, x2n+(hi/2)*k1_2);

        k3_1 = f1(tn+hi/2, x1n+(hi/2)*k2_1, x2n+(hi/2)*k2_2);
        k3_2 = f2(tn+hi/2, x1n+(hi/2)*k2_1, x2n+(hi/2)*k2_2);

        k4_1 = f1(tn+hi, x1n+hi*k3_1, x2n+hi*k3_2);
        k4_2 = f2(tn+hi, x1n+hi*k3_1, x2n+hi*k3_2);

        x1(i+1) = x1n + (hi/6)*(k1_1 + 2*k2_1 + 2*k3_1 + k4_1);
        x2(i+1) = x2n + (hi/6)*(k1_2 + 2*k2_2 + 2*k3_2 + k4_2);
        t(i+1) = tn + hi;
    end

    x1e = x1exacta(tf);
    x2e = x2exacta(tf);
    err1 = abs(x1e - x1(end));
    err2 = abs(x2e - x2(end));

    fprintf('%8.4f %18.10f %18.10f %18.2e %18.10f %18.10f %18.2e\n', ...
        hi, x1(end), x1e, err1, x2(end), x2e, err2);

    figure(1);
    plot(t,x1,estilos{m},'LineWidth',1.2);
    leg1{end+1} = ['RK4 h=' num2str(hi)];

    figure(2);
    plot(t,x2,estilos{m},'LineWidth',1.2);
    leg2{end+1} = ['RK4 h=' num2str(hi)];

    figure(3);
    plot(t,x1,estilos{m},'LineWidth',1.2);
    plot(t,x2,[estilos{m}(1) '--'],'LineWidth',1.2);
    leg3{end+1} = ['x_1 h=' num2str(hi)];
    leg3{end+1} = ['x_2 h=' num2str(hi)];
end

fprintf('---------------------------------------------------------------------------------------------------\n');

figure(1);
xlabel('t');
ylabel('x_1(t)');
title('Metodo de Runge-Kutta de 4o orden para x_1');
legend(leg1,'Location','best');
hold off;

figure(2);
xlabel('t');
ylabel('x_2(t)');
title('Metodo de Runge-Kutta de 4o orden para x_2');
legend(leg2,'Location','best');
hold off;

figure(3);
xlabel('t');
ylabel('x_1(t) y x_2(t)');
title('x_1 y x_2 juntas con RK4');
legend(leg3,'Location','best');
hold off;