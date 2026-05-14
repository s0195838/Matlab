function complete_lotka_volterra()
clear; close all; clc;


%% ==================== БЛОК НАСТРОЕК ====================

% Параметры модели
a = 1.2;    % скорость роста популяции жертв (альфа)
b = 0.8;    % скорость хищничества (бета)
c = 0.6;    % эффективность превращения жертв в хищников (гамма)
d_param = 0.9;  % скорость естественной гибели хищников (дельта)

fprintf('Параметры модели:\n');
fprintf('  α = %.2f (рост жертв)\n', a);
fprintf('  β = %.2f (хищничество)\n', b);
fprintf('  γ = %.2f (конверсия)\n', c);
fprintf('  δ = %.2f (смертность хищников)\n\n', d_param);

% Вычисление стационарных точек
x_star = d_param / c;
y_star = a / b;
fprintf('Стационарная точка (центр):\n');
fprintf('  E* = (%.4f, %.4f)\n', x_star, y_star);
fprintf('  Частота малых колебаний: ω = √(αδ) = %.4f\n', sqrt(a * d_param));
fprintf('  Период малых колебаний:   T = 2π/ω = %.4f\n\n', 2*pi/sqrt(a * d_param));

% Начальные условия (можно изменить для разных экспериментов)
x0 = 2.0;   % начальная популяция жертв
y0 = 1.0;   % начальная популяция хищников

fprintf('Начальные условия: x₀ = %.2f, y₀ = %.2f\n', x0, y0);

% Временной интервал
tspan_basic = [0, 50];
fprintf('Интервал интегрирования: [%.1f, %.1f] усл. ед. времени\n\n', ...
        tspan_basic(1), tspan_basic(2));

% Опции решателя для повышенной точности
options = odeset('RelTol', 1e-8, 'AbsTol', 1e-10, ...
                 'Stats', 'off');  % 'on' для вывода статистики

%% ==================== БАЗОВОЕ РЕШЕНИЕ ====================

fprintf('=========================================================\n');
fprintf('  Часть 1: Базовое решение\n');
fprintf('=========================================================\n\n');

fprintf('Выполняется численное интегрирование с помощью ode45...\n');

% Решение системы ОДУ
[t_basic, sol_basic] = ode45(@(t, y) lotka_volterra_rhs(t, y, a, b, c, d_param), ...
                             tspan_basic, [x0; y0], options);

x_basic = sol_basic(:, 1);  % популяция жертв
y_basic = sol_basic(:, 2);  % популяция хищников

fprintf('Решение получено успешно.\n');
fprintf('Количество точек интегрирования: %d\n', length(t_basic));

% Статистика решения
fprintf('Статистика популяции жертв:\n');
fprintf('  Минимум: %.4f, Максимум: %.4f, Среднее: %.4f\n', ...
        min(x_basic), max(x_basic), mean(x_basic));
fprintf('Статистика популяции хищников:\n');
fprintf('  Минимум: %.4f, Максимум: %.4f, Среднее: %.4f\n\n', ...
        min(y_basic), max(y_basic), mean(y_basic));

%% ==================== ВИЗУАЛИЗАЦИЯ (Часть 1) ====================

fprintf('Построение графиков базового решения...\n');

% Рисунок 1: Базовое решение
figure('Name', 'Базовое решение Лотки-Вольтерры', ...
       'Position', [50, 100, 1200, 500]);

% График зависимости численности от времени
subplot(1, 2, 1);
hold on;

% Заливка областей
fill([t_basic; flipud(t_basic)], ...
     [x_basic; zeros(size(x_basic))], ...
     'b', 'FaceAlpha', 0.1, 'EdgeColor', 'none');
fill([t_basic; flipud(t_basic)], ...
     [y_basic; zeros(size(y_basic))], ...
     'r', 'FaceAlpha', 0.1, 'EdgeColor', 'none');

% Основные кривые
plot(t_basic, x_basic, 'b-', 'LineWidth', 2, 'DisplayName', 'Жертвы x(t)');
plot(t_basic, y_basic, 'r-', 'LineWidth', 2, 'DisplayName', 'Хищники y(t)');

% Стационарные значения
yline(x_star, 'b--', 'LineWidth', 1, 'Alpha', 0.7, ...
      'DisplayName', sprintf('x* = %.2f', x_star));
yline(y_star, 'r--', 'LineWidth', 1, 'Alpha', 0.7, ...
      'DisplayName', sprintf('y* = %.2f', y_star));
grid on;
xlabel('Время t', 'FontSize', 12);
ylabel('Численность популяции', 'FontSize', 12);
title(sprintf('Динамика популяций (α=%.1f, β=%.1f, γ=%.1f, δ=%.1f)', ...
      a, b, c, d_param), 'FontSize', 13);
legend('Location', 'northeast', 'FontSize', 10);
xlim(tspan_basic);

% Фазовый портрет
subplot(1, 2, 2);
hold on;

% Траектория
plot(x_basic, y_basic, 'k-', 'LineWidth', 1.5, 'DisplayName', 'Траектория');

% Стационарная точка
plot(x_star, y_star, 'ko', 'MarkerSize', 10, ...
     'MarkerFaceColor', 'k', 'DisplayName', 'Центр (x*, y*)');

% Начальная и конечная точки
plot(x_basic(1), y_basic(1), 'bo', 'MarkerSize', 10, ...
     'MarkerFaceColor', 'b', 'DisplayName', 'Старт t=0');
plot(x_basic(end), y_basic(end), 'ro', 'MarkerSize', 10, ...
     'MarkerFaceColor', 'r', 'DisplayName', sprintf('Финиш t=%.0f', tspan_basic(2)));

% Нульклины (пунктирные линии)
x_limits = xlim();
y_limits = ylim();
plot(x_limits, [y_star, y_star], 'g--', 'LineWidth', 1.2, ...
     'DisplayName', 'dx/dt = 0');
plot([x_star, x_star], y_limits, 'm--', 'LineWidth', 1.2, ...
     'DisplayName', 'dy/dt = 0');

grid on;
xlabel('Популяция жертв x', 'FontSize', 12);
ylabel('Популяция хищников y', 'FontSize', 12);
title('Фазовый портрет', 'FontSize', 13);
legend('Location', 'best', 'FontSize', 9);
axis equal;

% Добавление текстовой информации
info_text = sprintf(['x_0 = %.2f, y_0 = %.2f\n', ...
                     'α = %.2f, β = %.2f\n', ...
                     'γ = %.2f, δ = %.2f'], ...
                    x0, y0, a, b, c, d_param);
text(x_limits(2)*0.95, y_limits(2)*0.85, info_text, ...
     'FontSize', 8, 'BackgroundColor', 'w', 'EdgeColor', 'k', ...
     'HorizontalAlignment', 'right', 'VerticalAlignment', 'top');

%% ==================== РАСШИРЕННЫЙ АНАЛИЗ ====================

fprintf('\n=========================================================\n');
fprintf('  Часть 2: Расширенный анализ\n');
fprintf('=========================================================\n\n');

% Начальные условия для ансамбля траекторий
initial_conditions = [
    0.8, 0.6;
    1.2, 0.7;
    1.8, 1.2;
    2.5, 1.8;
    3.0, 2.5;
    2.5, 3.0;
    1.5, 2.8;
    0.6, 2.2;
    1.0, 2.0;
    2.0, 1.0
];

fprintf('Ансамбль из %d начальных условий\n', size(initial_conditions, 1));
fprintf('Интервал интегрирования: [0, 60]\n\n');

% Временной интервал для расширенного анализа
tspan_extended = [0, 60];

fprintf('Выполняется интегрирование ансамбля траекторий...\n');

% Предварительное выделение памяти
trajectories_x = cell(size(initial_conditions, 1), 1);
trajectories_y = cell(size(initial_conditions, 1), 1);
trajectories_t = cell(size(initial_conditions, 1), 1);

% Решение для каждого начального условия
for i = 1:size(initial_conditions, 1)
    ic = initial_conditions(i, :);
    
    [t_temp, sol_temp] = ode45(@(t, y) lotka_volterra_rhs(t, y, a, b, c, d_param), ...
                               tspan_extended, ic, options);
    
    trajectories_t{i} = t_temp;
    trajectories_x{i} = sol_temp(:, 1);
    trajectories_y{i} = sol_temp(:, 2);
end

fprintf('Интегрирование ансамбля завершено.\n\n');

%% ==================== ВИЗУАЛИЗАЦИЯ (Часть 2) ====================

fprintf('Построение расширенных графиков...\n');

% Рисунок 2: Расширенный анализ
figure('Name', 'Расширенный анализ Лотки-Вольтерры', ...
       'Position', [100, 50, 1400, 600]);

% --- Фазовый портрет с полем направлений ---
subplot(2, 3, [1, 2, 4, 5]);  % занимает левую половину (2x2)
hold on;

% Построение сетки для поля направлений
x_grid = linspace(0, 4.5, 22);
y_grid = linspace(0, 4.0, 20);
[X, Y] = meshgrid(x_grid, y_grid);

% Вычисление векторного поля
U = a*X - b*X.*Y;
V = c*X.*Y - d_param*Y;

% Нормализация векторов (для единообразной длины стрелок)
norm = sqrt(U.^2 + V.^2);
U_norm = U ./ norm;
V_norm = V ./ norm;

% Поле направлений
quiver(X, Y, U_norm, V_norm, 0.35, 'Color', [0.7, 0.7, 0.7], ...
       'LineWidth', 0.5, 'DisplayName', 'Поле направлений');

% Нульклины
x_range = linspace(0, 4.5, 100);
plot(x_range, (a/b)*ones(size(x_range)), 'g--', 'LineWidth', 2, ...
     'DisplayName', sprintf('Нульклина dx/dt=0 (y=%.2f)', a/b));
y_range = linspace(0, 4.0, 100);
plot((d_param/c)*ones(size(y_range)), y_range, 'm--', 'LineWidth', 2, ...
     'DisplayName', sprintf('Нульклина dy/dt=0 (x=%.2f)', d_param/c));

% Стационарная точка
plot(x_star, y_star, 'ko', 'MarkerSize', 14, ...
     'MarkerFaceColor', 'k', 'DisplayName', 'Центр (x*, y*)');

% Цветовая схема для траекторий
colors = lines(size(initial_conditions, 1));

% Построение всех траекторий
for i = 1:size(initial_conditions, 1)
    % Фазовая траектория
    plot(trajectories_x{i}, trajectories_y{i}, ...
         'Color', colors(i, :), 'LineWidth', 1.3);
    
    % Начальная точка
    plot(initial_conditions(i, 1), initial_conditions(i, 2), 'o', ...
         'Color', colors(i, :), 'MarkerSize', 7, ...
         'MarkerFaceColor', colors(i, :));
end

% Подписи квадрантов на фазовой плоскости
text(3.5, 3.7, 'I: dx/dt<0, dy/dt>0', 'FontSize', 9, ...
     'BackgroundColor', 'w', 'EdgeColor', 'k');
text(0.5, 3.7, 'II: dx/dt<0, dy/dt<0', 'FontSize', 9, ...
     'BackgroundColor', 'w', 'EdgeColor', 'k');
text(0.5, 0.3, 'III: dx/dt>0, dy/dt<0', 'FontSize', 9, ...
     'BackgroundColor', 'w', 'EdgeColor', 'k');
text(3.5, 0.3, 'IV: dx/dt>0, dy/dt>0', 'FontSize', 9, ...
     'BackgroundColor', 'w', 'EdgeColor', 'k');

xlabel('Популяция жертв x', 'FontSize', 12);
ylabel('Популяция хищников y', 'FontSize', 12);
title('Фазовый портрет с полем направлений и ансамблем траекторий', ...
      'FontSize', 13);
xlim([0, 4.5]);
ylim([0, 4.0]);
grid on;
axis equal;
legend('Location', 'eastoutside', 'FontSize', 8);

% --- Временные зависимости для нескольких траекторий ---
subplot(2, 3, 3);  % правый верхний
hold on;

% Отображаем 4 репрезентативные траектории
selected_indices = [1, 3, 5, 7];
for idx = 1:length(selected_indices)
    i = selected_indices(idx);
    plot(trajectories_t{i}, trajectories_x{i}, ...
         'Color', colors(i, :), 'LineWidth', 1.5);
end
xlabel('Время t', 'FontSize', 11);
ylabel('Численность жертв x(t)', 'FontSize', 11);
title('Динамика жертв (выборка)', 'FontSize', 12);
grid on;
legend(arrayfun(@(i) sprintf('x_0=%.1f, y_0=%.1f', ...
        initial_conditions(i,1), initial_conditions(i,2)), ...
        selected_indices, 'UniformOutput', false), ...
       'Location', 'best', 'FontSize', 7);

% --- Временные зависимости хищников ---
subplot(2, 3, 6);  % правый нижний
hold on;

for idx = 1:length(selected_indices)
    i = selected_indices(idx);
    plot(trajectories_t{i}, trajectories_y{i}, ...
         'Color', colors(i, :), 'LineWidth', 1.5);
end
xlabel('Время t', 'FontSize', 11);
ylabel('Численность хищников y(t)', 'FontSize', 11);
title('Динамика хищников (выборка)', 'FontSize', 12);
grid on;
legend(arrayfun(@(i) sprintf('x_0=%.1f, y_0=%.1f', ...
        initial_conditions(i,1), initial_conditions(i,2)), ...
        selected_indices, 'UniformOutput', false), ...
       'Location', 'best', 'FontSize', 7);

sgtitle(sprintf(['Расширенный анализ модели Лотки-Вольтерры ', ...
        '(α=%.1f, β=%.1f, γ=%.1f, δ=%.1f)'], a, b, c, d_param), ...
        'FontSize', 14, 'FontWeight', 'bold');

%% ==================== АНАЛИЗ ВЛИЯНИЯ ПАРАМЕТРОВ ====================

fprintf('\n=========================================================\n');
fprintf('  Часть 3: Анализ влияния параметров\n');
fprintf('=========================================================\n\n');

% Параметры для вариации
param_multipliers = [0.7, 1.0, 1.3];  % множители
param_names = {'\alpha (рост жертв)', '\beta (хищничество)', ...
               '\gamma (конверсия)', '\delta (смертность)'};

fprintf('Анализ вариации параметров с множителями: [%.1f, %.1f, %.1f]\n', ...
        param_multipliers);

% Создание фигуры для анализа параметров
figure('Name', 'Влияние параметров модели', ...
       'Position', [50, 50, 1200, 900]);

colors_params = lines(length(param_multipliers));

for param_idx = 1:4
    subplot(2, 2, param_idx);
    hold on;
    legend_entries = cell(length(param_multipliers), 1);
    for mult_idx = 1:length(param_multipliers)
        % Установка значений параметров
        a_curr = a;
        b_curr = b;
        c_curr = c;
        d_curr = d_param;
        mult = param_multipliers(mult_idx);
        switch param_idx
            case 1
                a_curr = a * mult;
                legend_entries{mult_idx} = sprintf('α = %.2f', a_curr);
            case 2
                b_curr = b * mult;
                legend_entries{mult_idx} = sprintf('β = %.2f', b_curr);
            case 3
                c_curr = c * mult;
                legend_entries{mult_idx} = sprintf('γ = %.2f', c_curr);
            case 4
                d_curr = d_param * mult;
                legend_entries{mult_idx} = sprintf('δ = %.2f', d_curr);
        end
        % Решение системы
        [t_param, sol_param] = ode45(@(t, y) lotka_volterra_rhs(t, y, a_curr, b_curr, c_curr, d_curr), ...
                                     [0, 30], [x0; y0], options);
        % Фазовый портрет
        plot(sol_param(:, 1), sol_param(:, 2), ...
             'Color', colors_params(mult_idx, :), 'LineWidth', 1.8);
        % Стационарная точка
        x_star_curr = d_curr / c_curr;
        y_star_curr = a_curr / b_curr;
        plot(x_star_curr, y_star_curr, 'x', ...
             'Color', colors_params(mult_idx, :), ...
             'MarkerSize', 14, 'LineWidth', 2.5);
    end
    
    xlabel('Популяция жертв x', 'FontSize', 11);
    ylabel('Популяция хищников y', 'FontSize', 11);
    title(sprintf('Влияние параметра %s', param_names{param_idx}), ...
          'FontSize', 13);
    legend(legend_entries, 'Location', 'best', 'FontSize', 9);
    grid on;
    axis equal;
end

sgtitle('Анализ чувствительности модели к вариации параметров', ...
        'FontSize', 14, 'FontWeight', 'bold');

%% ==================== ДОПОЛНИТЕЛЬНЫЙ АНАЛИЗ ====================

fprintf('\n=========================================================\n');
fprintf('  Часть 4: Дополнительный анализ\n');
fprintf('=========================================================\n\n');

% Вычисление периода колебаний (по пересечениям стационарного значения)
fprintf('Вычисление периода колебаний для базового решения...\n');

period = compute_period(t_basic, x_basic, x_star);
fprintf('  Оценка периода колебаний: T ≈ %.4f усл. ед.\n', period);
fprintf('  Теоретическая оценка (для малых амплитуд): T ≈ %.4f усл. ед.\n', ...
        2*pi/sqrt(a * d_param));

% Проверка сохранения первого интеграла
fprintf('\nПроверка сохранения первого интеграла V(x,y)...\n');

V = compute_first_integral(x_basic, y_basic, a, b, c, d_param);
V_mean = mean(V);
V_std = std(V);
V_rel_error = V_std / abs(V_mean) * 100;

fprintf('  Среднее значение V: %.6f\n', V_mean);
fprintf('  Стандартное отклонение V: %.6f\n', V_std);
fprintf('  Относительная ошибка: %.4f%%\n', V_rel_error);

if V_rel_error < 1
    fprintf('  ✓ Первый интеграл сохраняется с высокой точностью\n');
elseif V_rel_error < 5
    fprintf('  ○ Первый интеграл сохраняется с приемлемой точностью\n');
else
    fprintf('  ✗ Значительное нарушение сохранения первого интеграла\n');
end

% Создание фигуры для дополнительного анализа
figure('Name', 'Дополнительный анализ', ...
       'Position', [150, 100, 1000, 500]);

% График первого интеграла
subplot(1, 2, 1);
plot(t_basic, V, 'k-', 'LineWidth', 1);
hold on;
yline(V_mean, 'r--', 'LineWidth', 1.5);
yline(V_mean + V_std, 'r:', 'LineWidth', 1);
yline(V_mean - V_std, 'r:', 'LineWidth', 1);
xlabel('Время t', 'FontSize', 11);
ylabel('V(x(t), y(t))', 'FontSize', 11);
title('Эволюция первого интеграла', 'FontSize', 12);
legend({'V(t)', 'Среднее', '±σ'}, 'Location', 'best', 'FontSize', 9);
grid on;

% График разности фаз
subplot(1, 2, 2);
% Нормализация для сравнения фаз
x_norm = (x_basic - mean(x_basic)) / std(x_basic);
y_norm = (y_basic - mean(y_basic)) / std(y_basic);
plot(t_basic, x_norm, 'b-', 'LineWidth', 1.5, 'DisplayName', 'Жертвы (норм.)');
hold on;
plot(t_basic, y_norm, 'r-', 'LineWidth', 1.5, 'DisplayName', 'Хищники (норм.)');
xlabel('Время t', 'FontSize', 11);
ylabel('Нормированная численность', 'FontSize', 11);
title('Сравнение фаз колебаний', 'FontSize', 12);
legend('Location', 'best', 'FontSize', 9);
grid on;
xlim([0, min(20, tspan_basic(2))]);  % показать первые 20 единиц времени

%% ==================== ЗАВЕРШЕНИЕ ====================

fprintf('\n=========================================================\n');
fprintf('  ВЫПОЛНЕНИЕ ПРОГРАММЫ ЗАВЕРШЕНО\n');
fprintf('=========================================================\n');
fprintf('Сгенерировано рисунков: 4\n');
fprintf('  Рис. 1: Базовое решение (временные зависимости + фазовый портрет)\n');
fprintf('  Рис. 2: Расширенный анализ (поле направлений + ансамбль траекторий)\n');
fprintf('  Рис. 3: Анализ влияния параметров\n');
fprintf('  Рис. 4: Дополнительный анализ (первый интеграл + фазы)\n');
fprintf('\nВсе вычисления выполнены успешно.\n');

end  % Конец основной функции complete_lotka_volterra

%% ==================== ЛОКАЛЬНЫЕ ФУНКЦИИ ====================

% ============================================================
%  Функция правых частей системы Лотки-Вольтерры
% ============================================================
function dydt = lotka_volterra_rhs(~, y, a, b, c, d_param)
    % Вычисление правых частей системы
    % Вход:
    %   t      - время (не используется, система автономна)
    %   y      - вектор [x; y] = [жертвы; хищники]
    %   a,b,c,d_param - параметры модели
    % Выход:
    %   dydt   - вектор производных [dx/dt; dy/dt]
    
    x = y(1);      % популяция жертв
    y_pred = y(2); % популяция хищников
    
    % Уравнения Лотки-Вольтерры
    dxdt = a * x - b * x * y_pred;       % динамика жертв
    dydt = c * x * y_pred - d_param * y_pred;  % динамика хищников
    
    dydt = [dxdt; dydt];
end

% ============================================================
%  Функция вычисления первого интеграла
% ============================================================
function V = compute_first_integral(x, y, a, b, c, d_param)
    % Вычисление первого интеграла системы Лотки-Вольтерры
    % V(x,y) = c*x - d*ln(x) + b*y - a*ln(y)
    %
    % Защита от логарифма нуля (теоретически x,y > 0 в модели)
    x_safe = max(x, 1e-10);
    y_safe = max(y, 1e-10);
    
    V = c * x - d_param * log(x_safe) + b * y - a * log(y_safe);
end

% ============================================================
%  Функция оценки периода колебаний
% ============================================================
function period = compute_period(t, x, threshold)
    % Оценка периода колебаний по пересечениям порогового значения
    % с положительной производной (восходящие пересечения)
    
    % Поиск пересечений
    crossings = [];
    for i = 2:length(t)
        if x(i-1) <= threshold && x(i) > threshold
            % Линейная интерполяция момента пересечения
            t_cross = t(i-1) + (threshold - x(i-1)) * ...
                      (t(i) - t(i-1)) / (x(i) - x(i-1));
            crossings = [crossings; t_cross];
        end
    end
    
    % Вычисление периода
    if length(crossings) >= 2
        periods = diff(crossings);
        period = mean(periods);
    else
        period = NaN;
        warning('Не удалось надежно определить период колебаний');
    end
end