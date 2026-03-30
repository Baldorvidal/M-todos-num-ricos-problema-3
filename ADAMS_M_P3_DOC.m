clc; clear; close all;

f1 = @(t,x1,x2) -x1 - 2*x2 + t.^2;
f2 = @(t,x1,x2) 0.5*x1 + 2*x2 + t;

x1ex = @(t) 2*t.^2 - 4*t + 8 ...
    - ((9*sqrt(5)+25)/5)*exp(((1-sqrt(5))/2)*t) ...
    - ((25-9*sqrt(5))/5)*exp(((1+sqrt(5))/2)*t);

x2ex = @(t) -0.5*t.^2 - 2 ...
    + ((sqrt(5)+15)/10)*exp(((1-sqrt(5))/2)*t) ...
    + ((15-sqrt(5))/10)*exp(((1+sqrt(5))/2)*t);

t0 = 0; tf = 2;
x10 = -2; x20 = 1;
H = [0.05 0.005 0.001];

fprintf('\n          ADAMS-MOULTON DE 4o ORDEN\n');
fprintf('---------------------------------------------------------------------------------------------------\n');
fprintf('%8s %18s %18s %18s %18s %18s %18s\n', ...
    'h','x1_aprox(tf)','x1_exacta(tf)','error x1','x2_aprox(tf)','x2_exacta(tf)','error x2');
fprintf('---------------------------------------------------------------------------------------------------\n');

tt = linspace(t0,tf,2000);
estilos = {'ro-','b*-','g^-'};

figure(1); hold on; grid on;
plot(tt,x1ex(tt),'k','LineWidth',2);
leg1 = {'Exacta'};

figure(2); hold on; grid on;
plot(tt,x2ex(tt),'k','LineWidth',2);
leg2 = {'Exacta'};

figure(3); hold on; grid on;
plot(tt,x1ex(tt),'k--','LineWidth',2);
plot(tt,x2ex(tt),'k','LineWidth',2);
leg3 = {'x_1 exacta','x_2 exacta'};

for m = 1:length(H)

    h = H(m);
    N = round((tf-t0)/h);

    t = zeros(N+1,1);
    x1 = zeros(N+1,1);
    x2 = zeros(N+1,1);

    t(1)=t0; x1(1)=x10; x2(1)=x20;

    % -------- ARRANQUE RK4 (3 pasos) --------
    for i = 1:3
        t(i+1) = t(i) + h;

        k1_1 = f1(t(i),x1(i),x2(i));
        k1_2 = f2(t(i),x1(i),x2(i));

        k2_1 = f1(t(i)+h/2, x1(i)+h*k1_1/2, x2(i)+h*k1_2/2);
        k2_2 = f2(t(i)+h/2, x1(i)+h*k1_1/2, x2(i)+h*k1_2/2);

        k3_1 = f1(t(i)+h/2, x1(i)+h*k2_1/2, x2(i)+h*k2_2/2);
        k3_2 = f2(t(i)+h/2, x1(i)+h*k2_1/2, x2(i)+h*k2_2/2);

        k4_1 = f1(t(i)+h, x1(i)+h*k3_1, x2(i)+h*k3_2);
        k4_2 = f2(t(i)+h, x1(i)+h*k3_1, x2(i)+h*k3_2);

        x1(i+1) = x1(i) + (h/6)*(k1_1+2*k2_1+2*k3_1+k4_1);
        x2(i+1) = x2(i) + (h/6)*(k1_2+2*k2_2+2*k3_2+k4_2);
    end

    % -------- ADAMS-MOULTON 4 --------
    for i = 4:N
        t(i+1) = t(i)+h;

        f1n  = f1(t(i),x1(i),x2(i));
        f1n1 = f1(t(i-1),x1(i-1),x2(i-1));
        f1n2 = f1(t(i-2),x1(i-2),x2(i-2));
        f1n3 = f1(t(i-3),x1(i-3),x2(i-3));

        f2n  = f2(t(i),x1(i),x2(i));
        f2n1 = f2(t(i-1),x1(i-1),x2(i-1));
        f2n2 = f2(t(i-2),x1(i-2),x2(i-2));
        f2n3 = f2(t(i-3),x1(i-3),x2(i-3));

        % Predictor (AB4)
        x1p = x1(i) + (h/24)*(55*f1n - 59*f1n1 + 37*f1n2 - 9*f1n3);
        x2p = x2(i) + (h/24)*(55*f2n - 59*f2n1 + 37*f2n2 - 9*f2n3);

        % Corrector (AM4)
        x1(i+1) = x1(i) + (h/24)*(9*f1(t(i+1),x1p,x2p) + 19*f1n - 5*f1n1 + f1n2);
        x2(i+1) = x2(i) + (h/24)*(9*f2(t(i+1),x1p,x2p) + 19*f2n - 5*f2n1 + f2n2);
    end

    x1_exact = x1ex(tf);
    x2_exact = x2ex(tf);
    error1 = abs(x1_exact - x1(end));
    error2 = abs(x2_exact - x2(end));

    fprintf('%8.4f %18.10f %18.10f %18.2e %18.10f %18.10f %18.2e\n', ...
        h, x1(end), x1_exact, error1, x2(end), x2_exact, error2);

    figure(1);
    plot(t,x1,estilos{m},'LineWidth',1.5);
    leg1{end+1} = ['h = ' num2str(h)];

    figure(2);
    plot(t,x2,estilos{m},'LineWidth',1.5);
    leg2{end+1} = ['h = ' num2str(h)];

    figure(3);
    plot(t,x1,estilos{m},'LineWidth',1.5);
    plot(t,x2,[estilos{m}(1) '--'],'LineWidth',1.5);
    leg3{end+1} = ['x_1, h = ' num2str(h)];
    leg3{end+1} = ['x_2, h = ' num2str(h)];
end

fprintf('---------------------------------------------------------------------------------------------------\n');

figure(1);
title('Adams-Moulton 4o Orden para x_1');
xlabel('t'); ylabel('x_1(t)');
legend(leg1,'Location','best');

figure(2);
title('Adams-Moulton 4o Orden para x_2');
xlabel('t'); ylabel('x_2(t)');
legend(leg2,'Location','best');

figure(3);
title('x_1 y x_2 juntas (Adams-Moulton 4)');
xlabel('t'); ylabel('x_1(t), x_2(t)');
legend(leg3,'Location','best');