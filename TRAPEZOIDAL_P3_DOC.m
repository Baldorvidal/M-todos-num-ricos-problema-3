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

tol = 1e-10;
maxIter = 100;

fprintf('\n                 METODO TRAPEZOIDAL\n');
fprintf('---------------------------------------------------------------------------------------------------\n');
fprintf('%8s %18s %18s %18s %18s %18s %18s\n', ...
    'h','x1_aprox(tf)','x1_exacta(tf)','error x1','x2_aprox(tf)','x2_exacta(tf)','error x2');
fprintf('---------------------------------------------------------------------------------------------------\n');

tt = linspace(t0,tf,2000);
estilos = {'ro-','b*-','g^-'};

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
        t(i+1) = t(i) + h;

        tn = t(i);
        tnp1 = t(i+1);

        x1n = x1(i);
        x2n = x2(i);

        F = @(Z) [Z(1) - x1n - (h/2)*(f1(tn,x1n,x2n) + f1(tnp1,Z(1),Z(2)));
                  Z(2) - x2n - (h/2)*(f2(tn,x1n,x2n) + f2(tnp1,Z(1),Z(2)))];

        Z = [x1n + h*f1(tn,x1n,x2n);
             x2n + h*f2(tn,x1n,x2n)];

        for k = 1:maxIter
            dz1 = 1e-8*max(1,abs(Z(1)));
            dz2 = 1e-8*max(1,abs(Z(2)));

            J = zeros(2,2);
            J(:,1) = (F([Z(1)+dz1; Z(2)]) - F([Z(1)-dz1; Z(2)])) / (2*dz1);
            J(:,2) = (F([Z(1); Z(2)+dz2]) - F([Z(1); Z(2)-dz2])) / (2*dz2);

            Znew = Z - J\F(Z);

            if norm(Znew-Z,inf) < tol
                Z = Znew;
                break;
            end

            Z = Znew;
        end

        x1(i+1) = Z(1);
        x2(i+1) = Z(2);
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
title('Metodo Trapezoidal para x_1');
xlabel('t');
ylabel('x_1(t)');
legend(leg1,'Location','best');

figure(2);
title('Metodo Trapezoidal para x_2');
xlabel('t');
ylabel('x_2(t)');
legend(leg2,'Location','best');

figure(3);
title('x_1 y x_2 juntas con Metodo Trapezoidal');
xlabel('t');
ylabel('x_1(t), x_2(t)');
legend(leg3,'Location','best');