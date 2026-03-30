clc; clear; close all;

x1exacta = @(t) 2*t.^2 - 4*t + 8 ...
    - ((9*sqrt(5)+25)/5)*exp(((1-sqrt(5))/2)*t) ...
    - ((25-9*sqrt(5))/5)*exp(((1+sqrt(5))/2)*t);

x2exacta = @(t) -0.5*t.^2 - 2 ...
    + ((sqrt(5)+15)/10)*exp(((1-sqrt(5))/2)*t) ...
    + ((15-sqrt(5))/10)*exp(((1+sqrt(5))/2)*t);

f1 = @(t,x1,x2) -x1 - 2*x2 + t.^2;
f2 = @(t,x1,x2) 0.5*x1 + 2*x2 + t;

t0 = 0;
tf = 2;
x10 = -2;
x20 = 1;
hVec = [0.05 0.005 0.001];
tol = 1e-8;
maxIter = 50;

estilos = {'ro-','b*-','g^-','ms-'};

% ===== GRAFICA x1 =====
figure(1);
hold on; grid on;
tex = linspace(t0,tf,2000);
plot(tex,x1exacta(tex),'k','LineWidth',2);
leg1 = {'Exacta'};

% ===== GRAFICA x2 =====
figure(2);
hold on; grid on;
plot(tex,x2exacta(tex),'k','LineWidth',2);
leg2 = {'Exacta'};

% ===== NUEVA GRAFICA COMBINADA =====
figure(3);
hold on; grid on;
plot(tex,x1exacta(tex),'k--','LineWidth',2);
plot(tex,x2exacta(tex),'k','LineWidth',2);
leg3 = {'x1 exacta','x2 exacta'};

fprintf('                    METODO DE EULER REGRESIVO\n');
fprintf('-----------------------------------------------------------------------------------------------\n');
fprintf('%8s %18s %18s %18s %18s %18s %18s\n', ...
    'h','x1_aprox(tf)','x1_exacta(tf)','error x1','x2_aprox(tf)','x2_exacta(tf)','error x2');
fprintf('-----------------------------------------------------------------------------------------------\n');

for m = 1:length(hVec)
    h = hVec(m);
    N = round((tf-t0)/h);

    t = zeros(1,N+1);
    x1 = zeros(1,N+1);
    x2 = zeros(1,N+1);

    t(1) = t0;
    x1(1) = x10;
    x2(1) = x20;

    for i = 1:N
        tn1 = t(i) + h;
        Xn = [x1(i); x2(i)];
        Xnp1 = newtonEulerRegresivoSistema(f1,f2,tn1,Xn,h,tol,maxIter);
        t(i+1) = tn1;
        x1(i+1) = Xnp1(1);
        x2(i+1) = Xnp1(2);
    end

    x1e = x1exacta(tf);
    x2e = x2exacta(tf);
    err1 = abs(x1e - x1(end));
    err2 = abs(x2e - x2(end));

    fprintf('%8.4f %18.10f %18.10f %18.2e %18.10f %18.10f %18.2e\n', ...
        h, x1(end), x1e, err1, x2(end), x2e, err2);

    % ---- GRAFICAS INDIVIDUALES ----
    figure(1);
    plot(t,x1,estilos{m},'LineWidth',1.2);
    leg1{end+1} = ['Euler regresivo h=' num2str(h)];

    figure(2);
    plot(t,x2,estilos{m},'LineWidth',1.2);
    leg2{end+1} = ['Euler regresivo h=' num2str(h)];

    % ---- GRAFICA COMBINADA ----
    figure(3);
    plot(t,x1,estilos{m},'LineWidth',1.2);
    plot(t,x2,[estilos{m}(1) '--'],'LineWidth',1.2);
    leg3{end+1} = ['x1 h=' num2str(h)];
    leg3{end+1} = ['x2 h=' num2str(h)];
end

fprintf('-----------------------------------------------------------------------------------------------\n');

figure(1);
xlabel('t'); ylabel('x_1(t)');
title('Metodo de Euler regresivo para x_1');
legend(leg1,'Location','best');
hold off;

figure(2);
xlabel('t'); ylabel('x_2(t)');
title('Metodo de Euler regresivo para x_2');
legend(leg2,'Location','best');
hold off;

figure(3);
xlabel('t'); ylabel('x_1(t) y x_2(t)');
title('x_1 y x_2 juntos (Euler regresivo)');
legend(leg3,'Location','best');
hold off;

function Xnp1 = newtonEulerRegresivoSistema(f1,f2,tn1,Xn,h,tol,maxIter)
    g = @(Z) [Z(1) - Xn(1) - h*f1(tn1,Z(1),Z(2));
              Z(2) - Xn(2) - h*f2(tn1,Z(1),Z(2))];

    Z = Xn;

    for k = 1:maxIter
        G = g(Z);

        J = zeros(2,2);
        dz1 = 1e-8*max(1,abs(Z(1)));
        dz2 = 1e-8*max(1,abs(Z(2)));

        J(:,1) = (g([Z(1)+dz1; Z(2)]) - g([Z(1)-dz1; Z(2)])) / (2*dz1);
        J(:,2) = (g([Z(1); Z(2)+dz2]) - g([Z(1); Z(2)-dz2])) / (2*dz2);

        if abs(det(J)) < 1e-14
            error('Jacobiano casi singular');
        end

        Znew = Z - J\G;

        if norm(Znew-Z,inf) < tol
            Xnp1 = Znew;
            return;
        end

        Z = Znew;
    end

    Xnp1 = Znew;
end